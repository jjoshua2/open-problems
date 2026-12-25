"""The rounds state of qmbl-gas-rounds (state.py) for many walkers at once on a GPU: log|psi| and sign, gradient, derivatives over the numbers, local energy, moves.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person.

Everything here is written for one walker and batched by jax.vmap; `many` runs a function over the walkers in pieces that fit into memory. Positions are in units of rs inside
(so single precision has the same meaning at every density) and in bohr only in the state files.

Laplacian. One round is z' = z + M(z), log|psi| gets U(z), and l is the derivative of log|psi| over z'. With J = dz/dx and P = J J^T
    Laplacian of log|psi| = sum over rounds of tr[ P Hessian( U + l.M ) ] + tr[ P Hessian( log|det| ) ],
so only J is carried forward, and the derivatives l come from one backward pass. In a round
    F_i = sum_j phi(d_ij)                        what electron i sums over its neighbours (any function of the separation)
    M_i = lim( own(F_i) + sum_j B(d_ij) S(F_j) )  S: linear in F
and the trace is taken apart so that automatic differentiation works only on functions of one pair (phi, B) or of one electron (own, lim), which are tiny, and all large sums are matrix
products. A new sum over neighbours or a new product in `own` needs no new formula here."""

import functools

import jax
import jax.numpy as jnp
import numpy as np
from jax import lax
from jax.scipy.special import erfc

import state
from helpers import complete, ewald
from state import LIFT_B, LIFT_S, STEP, WINDOWS, Cell, lift_table

jax.config.update('jax_enable_x64', True)
jax.config.update('jax_default_matmul_precision', 'highest')  # GPUs since Ampere multiply matrices with 10 instead of 23 bits by default
MIX = (6.0, 3.0, 1.5, 0.75)


def bump(t):
    """cubic B-spline of unit spacing"""
    t = jnp.abs(t)
    return jnp.where(t < 1, 2 / 3 - t**2 + t**3 / 2, jnp.where(t < 2, (2 - t) ** 3 / 6, 0.0))


def _lu(A):
    lu, piv, perm = lax.linalg.lu(A)
    d = jnp.diagonal(lu)
    odd = (piv != jnp.arange(len(piv))).sum() + (d < 0).sum()
    return lu, perm, jnp.where(odd % 2, -1.0, 1.0).astype(A.dtype), jnp.log(jnp.abs(d)).sum()


def _inverse(lu, perm):
    one = jnp.eye(len(perm), dtype=lu.dtype)[perm]
    y = lax.linalg.triangular_solve(lu, one, left_side=True, lower=True, unit_diagonal=True)
    return lax.linalg.triangular_solve(lu, y, left_side=True, lower=False)


@jax.custom_vjp
def logdet(A):
    """sign and log|det|; backwards the same factors give the inverse"""
    return _lu(A)[2:]


logdet.defvjp(lambda A: (lambda t: (t[2:], t[:2]))(_lu(A)), lambda t, c: (c[1] * _inverse(*t).T,))


@jax.custom_vjp
def solved(A):
    """sign, log|det| and inverse from one factorisation"""
    lu, perm, sign, val = _lu(A)
    return sign, val, _inverse(lu, perm)


def _solved(A):
    t = solved(A)
    return t, t[2]


solved.defvjp(_solved, lambda M, c: (c[1] * M.T - M.T @ c[2] @ M.T,))


class Gas:
    """near: how many electrons (itself included) one electron may have within the range of its sums; 0: chosen here, all of them in small cells. A longer list than needed only costs time, one
    that is too short is noticed (`short` in the results), and devices.Crowd then does the same again with a longer one"""

    def __init__(s, instance, p, real='float32', det='float64', near=0, digits=0.0, piece=32):
        s.longer = lambda: Gas(instance, p, real, det, min(s.n, int(1.6 * s.slots)), digits, piece)
        q = instance['params']
        s.instance, s.nup, s.n, s.rs = instance, int(q['N_up']), int(q['N_up']) + int(q['N_dn']), float(q['rs'])
        s.cell = c = Cell(instance['lattice'], s.n)
        s.real, s.det = np.dtype(real), np.dtype(det)
        p = {k: np.asarray(v) for k, v in complete(p).items()}
        rest = set(p) - {*'tcbfm', *'cs bs cq first top reach lattice down order star ramp wave wide mid span joint P2 far'.split(), *(f'{k}{r}' for r in range(len(p['top'])) for k in 'uhqHVWeEBCALJNOxXYD')}
        if rest:
            raise ValueError(f'this state has terms that gas.py does not know: {sorted(rest)}')
        s.joint = 'joint' in p  # one determinant of all electrons
        if s.joint and p['cq'].size:
            raise ValueError('lifts need a determinant for each spin')
        n, D, s.dim, s.rounds = s.n, c.dim, c.dim, len(p['top'])
        s.ch, s.K = p['u0'].shape
        s.first, s.G, s.L, s.M = int(p['first']), p['e0'].size, p['B0'].shape[0], p['q0'].size
        s.gr, s.lr, s.stars = s.G // s.ch, s.L // s.ch, s.M // WINDOWS
        s.names = ['t', 'c', 'b', 'cs', 'bs', 'f', 'm', 'cq'] + [f'{k}{r}' for r in range(s.rounds) for k in ('u', 'H', 'V', 'W', 'e', 'E', 'B', 'C', 'A', 'L', 'J', 'N', 'O', 'x', 'X', 'Y')]
        s.names += [f'D{r}' for r in range(s.rounds)] + ['P2']  # the trained numbers, in the order of train/engine.py
        s.shape = {k: p[k].shape for k in s.names}
        e = np.cumsum([0] + [int(np.prod(s.shape[k])) for k in s.names])
        s.where, s.size = {k: slice(e[i], e[i + 1]) for i, k in enumerate(s.names)}, int(e[-1])
        f = s.f = lambda a: np.asarray(a, s.real)
        s.box, s.points, s.rc, s.reach = f(c.box), f(c.points), float(c.rc), float(p.get('reach', c.rc))
        s.wide, s.span, s.powers, s.mid = float(p['wide']), float(p['span']), [len(p[f'D{r}']) for r in range(s.rounds)], f(p['mid'])
        s.range = max(min(s.reach, (s.first + s.gr + 1) * STEP), s.wide if s.M else 0.0)  # of the sums over neighbours: where the last radial function ends
        if max(s.reach, s.range, s.span if any(s.powers) else 0.0) > s.rc * (1 + 1e-9):
            raise ValueError(f'reach, wide or span end beyond half the shortest period {s.rc}')
        mean = s.range**D
        s.slots = min(n, near or int(1.5 * mean + 16))
        if s.slots > 0.7 * n and not near:
            s.slots = n
        s.dense, s.piece = s.slots == n, piece
        up = np.arange(n) < s.nup
        s.like, s.off = up[:, None] == up, ~np.eye(n, dtype=bool)
        s.touch = s.like | (s.joint and s.ch == 1)  # pairs with the contact term of equal spins; with one determinant and one kind of partners all of them
        s.tri = np.triu_indices(D)
        s.twice = f(np.where(s.tri[0] == s.tri[1], 1.0, 2.0))
        s.sym = np.zeros((D, D), int)
        s.sym[s.tri] = s.sym[s.tri[::-1]] = np.arange(len(s.tri[0]))
        # waves of the whole cell
        shells = len(p['c'])
        use = c.k2 <= c.shells[shells - 1] if shells else np.zeros(len(c.k2), bool)
        s.kw, s.ks, s.both = f(c.k[use]), np.searchsorted(c.shells, c.k2[use]), p['cs'].shape[1] > 0  # both: waves of the spin density too
        assert p['cs'].shape == p['bs'].shape and p['cs'].shape[1] in (0, shells)
        s.top, s.zero = f(p['top']), [f(np.concatenate([p[f'h{r}'].ravel(), p[f'q{r}'].ravel()])) for r in range(s.rounds)]
        order = np.asarray(p['order'], float) if 'order' in p and p['f'].size else np.zeros((0, D + 1))
        s.po, star = f(order[:, :-1]), np.asarray(p.get('star', []), int)[: len(order)]
        s.star = f(np.eye(p['f'].shape[1])[star]) if len(order) else np.zeros((0, 0), s.real)
        s.count, s.along = f(s.star.sum(0)), f(D / np.maximum((order[:, :-1] ** 2).sum(1), 1e-30))
        s.turn = f(np.concatenate([np.where(up[:, None], 1.0, order[:, -1]), np.where(up, 1.0, -1.0)[:, None]], 1))  # sign of every wave of the lattice for every electron; last its spin
        s.other = f(order[:, -1])
        s.ramp = f(p['ramp']) if 'ramp' in p and len(order) else None
        assert s.ramp is None or s.ramp.shape == (p['f'].shape[1], 2), 'ramp: strength and limit for every star'
        s.lattice = f(p['lattice']) if 'lattice' in p else None
        if s.lattice is not None:
            s.planes, s.down = f(2 * np.pi * np.linalg.inv(p['lattice']).T), f(np.where(up[:, None], 1.0, np.asarray(p['down'], float)))
        g, parts = lambda a: np.asarray(a, s.det), []
        for lo, hi, w in zip((0, s.nup), (s.nup, n), p['wave'][: 1 + (s.nup < n)]):
            if s.joint and (p['wave'][0] == p['wave'][-1]).all():  # the same orbitals for both spins
                lo, hi = 0, n * (lo == 0)
            w = w[: n if s.joint else hi - lo]
            w = w[:, : max(1, int((w[..., D + 1] != 0).sum(1).max()))]
            if hi > lo:
                parts.append((lo, hi, g(w[..., :D].reshape(-1, D)), g(w[..., D]), g(w[..., D + 1]), g(np.exp(-w[..., -1:] / np.array(MIX)))))
        s.dets = [(0, n, parts)] if s.joint else [(a[0], a[1], [a]) for a in parts]  # first and last electron of each determinant, and its rows in parts with the same orbitals
        s.kap, s.own_e, s.gw, s.gi = ewald(c, digits or (5.1 if s.real == np.float64 else 4.3))
        s.gw, s.gi = f(s.gw), f(s.gi)
        s.lift, s.closed, s.second = None, True, None  # closed: `last_lap` has formulas for all terms at the determinants
        if p['P2'].size:  # second-order terms: where their functions end, and their widths; the second derivatives go the slow way
            if not hasattr(state, 'WIDTH'):
                raise ValueError('P2: the state.py in this folder does not know this term, copy the one of the package that has it')
            s.second, s.closed = (min(float(p.get('far', c.rc)), float(c.rc)), g(state.WIDTH)), False
        if p['cq'].size:
            t, Q = lift_table(instance['lattice'], s.nup, n - s.nup)
            s.lift = [dict(K=g(w['K']), a=w['a'], i=w['i'], q=w['q'], s=g(w['s']), w=g(np.exp(-w['d'] * np.array(LIFT_B)[:, None]))) for w in t]
            s.nq, s.Fs = len(Q), g(np.exp(-np.outer(LIFT_S, (Q**2).sum(1))) * 2 * len(c.points) / c.box.prod())

    # numbers of the state: as a dictionary (`num`), as one vector in the order of train/engine.py, and back into the arrays of a state file
    def numbers(s, p):
        p = complete(p)
        return {k: jnp.asarray(np.asarray(p[k], float), s.real) for k in s.names}

    def flat(s, p):
        p = complete(p)
        return np.concatenate([np.ravel(p[k]) for k in s.names]).astype(float)

    def unflat(s, v, p):
        p = complete(p)
        return {**p, **{k: np.array(v[w], float).reshape(np.shape(p[k])) for k, w in s.where.items()}}

    # ---- geometry
    # Sums over the two or three components are written out: a reduction would end the loop in which the compiler does all steps for one pair, and every array between two loops costs memory traffic.
    def square(s, d):
        return sum(d[..., k] ** 2 for k in range(s.dim))

    def nearest(s, d):
        """separation from the nearest copy and its square; which copy that is counts as constant in derivatives"""
        best, c = None, lax.stop_gradient(d)
        for q in s.points:
            shift = [q[k] + s.box[k] * jnp.round((c[..., k] - q[k]) / s.box[k]) for k in range(s.dim)]
            r2 = sum((c[..., k] - shift[k]) ** 2 for k in range(s.dim))
            best = (shift, r2) if best is None else ([jnp.where(r2 < best[1], a, b) for a, b in zip(shift, best[0])], jnp.minimum(r2, best[1]))
        d = [d[..., k] - best[0][k] for k in range(s.dim)]
        return jnp.stack(d, -1), sum(a**2 for a in d)

    def pairs(s, z):
        d, r2 = s.nearest(z[:, None] - z[None])
        return d, jnp.where(s.off, r2, 1.0)

    def around(s, z, d, r2):
        """what every electron sees: which electrons (itself among them), separations (harmless ones where it doesn't count), 1 where it counts, same spin; and if the list was too short"""
        if s.dense:
            idx, like, short = np.broadcast_to(np.arange(s.n), (s.n, s.n)), s.like, jnp.array(False)
            on = s.off & (r2 < s.range**2)
        else:
            t, i = lax.top_k(-lax.stop_gradient(jnp.where(s.off, r2, -1.0)), s.slots + 1)
            idx, short = i[:, :-1], (-t[:, -1] < s.range**2).any()
            like = (idx < s.nup) == (np.arange(s.n)[:, None] < s.nup)
            d, r2 = s.nearest(z[:, None] - z[idx])
            on = (idx != np.arange(s.n)[:, None]) & (r2 < s.range**2)
        aside = jnp.zeros(s.dim, s.real).at[0].set(0.5 * s.reach)
        return idx, jnp.where(on[..., None], d, aside), on.astype(s.real), like, short

    # ---- functions of one pair
    # The derivatives of both functions of the distance are worked out on the way forward, so that the way back is one product.
    def _pair(s, u, r, like, first):
        t = r / STEP
        i = jnp.floor(t).astype(int)
        t = t - i
        tab = jnp.concatenate([u, jnp.zeros((s.ch, 1), u.dtype)], 1)
        kind = 0 if s.ch == 1 else jnp.where(like, 0, 1)
        f = sum(bump(t - k) * tab[kind, jnp.minimum(jnp.abs(i + k), s.K)] for k in (-1, 0, 1, 2))
        if first:
            slope = s.rs * jnp.where(like, 1 / 4 if s.dim == 3 else 1 / 3, 1 / 2 if s.dim == 3 else 1.0).astype(s.real)
            size = (jnp.where(like, 2.4, 1.5) / np.sqrt(s.rs)).astype(s.real)
            f = f - slope * size * jnp.exp(-r / size)
        return f * jnp.clip(1 - (r / s.rc) ** 2, 0, None) ** 3

    def pair(s, u, r, like, first):
        """the pair function in U, zero from rc on"""

        @jax.custom_jvp
        def f(u, r):
            return s._pair(u, r, like, first)

        @f.defjvp
        def rule(x, dx):
            y, y1 = jax.jvp(lambda r: s._pair(x[0], r, like, first), (x[1],), (jnp.ones_like(x[1]),))
            return y, y1 * dx[1] + s._pair(dx[0], x[1], like, False)  # linear in the numbers

        return f(u, r)

    def _radial(s, r):
        k = s.first + np.arange(s.gr)
        t = r[..., None] / STEP
        return (bump(t - k) + jnp.where(k > 0, bump(t + k), 0.0)) * jnp.clip(1 - (r[..., None] / s.reach) ** 2, 0, None) ** 3

    def radial(s, r):
        """the radial functions of the sums over neighbours"""

        @jax.custom_jvp
        def f(r):
            return s._radial(r)

        @f.defjvp
        def rule(r, dr):
            g, g1 = jax.jvp(s._radial, r, (jnp.ones_like(r[0]),))
            return g, g1 * dr[0][..., None]

        return f(r)

    def view(s, d, like):
        """the waves of the lattice at a neighbour as seen from an electron, in windows of the distance"""
        a, y = d @ s.po.T, jnp.where(jnp.asarray(like)[..., None], 1.0, s.other).astype(s.real)
        t = jnp.clip(1 - (d**2).sum(-1) / s.wide**2, 0, None)[..., None]
        win = t**3 * (1 - t) ** np.arange(WINDOWS)
        star = s.star[:, : s.stars]
        q = (jnp.cos(a) * y) @ (star / s.count[: s.stars])
        w = jnp.einsum('...k,kt,ka->...ta', jnp.sin(a) * y, star * s.along[:, None] / s.count[: s.stars], s.po)
        return (q[..., None] * win[..., None, :]).reshape(*d.shape[:-1], s.M), -(w[..., None, :] * win[..., None, :, None]).reshape(*d.shape[:-1], s.M, s.dim)

    def phi(s, d, like):
        """what one neighbour at separation d adds to the sums, as one vector: h, v, Q (upper triangle), then the lattice around the electron"""
        g = s.radial(jnp.sqrt((d**2).sum()))
        v, Q = g[:, None] * d, g[: s.lr, None] * d[s.tri[0]] * d[s.tri[1]]
        kinds = [1.0] if s.ch == 1 else [like, 1 - like]
        out = [(a * y).ravel() for a in (g, v, Q) for y in kinds]
        if s.M:
            out += [a.ravel() for a in s.view(d, like > 0.5)]
        return jnp.concatenate(out)

    def tells(s, d, like):
        """B(d): the move that one unit of every number told by the neighbour gives, (dim, kinds * radial functions * (1 + 2 dim))"""
        g, one = s.radial(jnp.sqrt((d**2).sum())), jnp.eye(s.dim, dtype=s.real)
        b = jnp.concatenate([d[None], one, d[:, None] * d], 0)[None] * g[:, None, None]  # radial function, what is told, component
        return jnp.concatenate([b * y for y in ([1.0] if s.ch == 1 else [like, 1 - like])]).reshape(-1, s.dim).T

    # ---- functions of one electron
    def at(s, q, y):
        """the numbers q of a round for an electron that sees the order y around it: those of the moves gain D[0] y + D[1] y^2 + ...; y is empty in rounds without D"""
        if not len(q['D']):
            return q
        gain, e, out = jnp.zeros_like(q['D'][0]), 0, dict(q)
        for d in q['D'][::-1]:
            gain = (gain + d) * y[0]
        for k in 'eEBCAL':
            out[k], e = q[k] + gain[e : e + q[k].size].reshape(q[k].shape), e + q[k].size
        return out

    def apart(s, F):
        D, T = s.dim, len(s.tri[0])
        e = np.cumsum([0, s.G, s.G * D, s.L * T, s.M, s.M * D])
        return [F[a:b].reshape(w) for a, b, w in zip(e, e[1:], ((s.G,), (s.G, D), (s.L, T), (s.M,), (s.M, D)))]

    def own(s, q, top, h, v, Q, a, way):
        """from the sums of one electron (h and a without their means): its share w of U, kept finite, and the part of its move that depends on these sums alone"""
        up = lambda x, m: jnp.zeros((m, m), x.dtype).at[np.triu_indices(m)].set(x)
        w = h @ (up(q['H'], s.G) @ h) + (v * (up(q['V'], s.G) @ v)).sum() + (Q * s.twice * (up(q['W'], s.L) @ Q)).sum()
        xi = (q['e'] + q['E'] @ h) @ v + jnp.einsum('mab,mb->a', jnp.tensordot(q['B'], Q, (0, 0))[:, s.sym], v)
        if s.M:
            w = w + a @ q['J'] + a @ (up(q['N'], s.M) @ a) + (a @ q['O']) @ h
            xi = xi + (q['x'] + q['X'] @ jnp.concatenate([h, a])) @ way + (q['Y'] @ a) @ v
        return w / jnp.sqrt(1 + (w / top[0]) ** 2), xi

    def told(s, q, h, v):  # what an electron tells its neighbours, (functions, 1 + 2 dim)
        return jnp.concatenate([(q['C'] @ h)[:, None], q['A'] @ v, q['L'] @ v], 1)

    def limit(s, xi, top):
        return xi / jnp.sqrt(1 + (xi**2).sum(-1, keepdims=True) / top[1] ** 2)

    def strength(s, A, B):  # powers of the order of each star
        return ((A**2 + B**2) @ (s.star / s.count))[:, None] ** np.arange(4)

    # ---- sums over the whole cell: order of the lattice, density waves. s: the sums of `waves` over all electrons
    def waves(s, r, z, turn):
        a, b = s.po @ z, s.kw @ z
        out = [turn[:-1] * jnp.cos(a) / s.n, turn[:-1] * jnp.sin(a) / s.n]
        if r == 0:  # density waves, and with `both` those of the spin density
            out += [y * f(b) for y in ([1.0, turn[-1]] if s.both else [1.0]) for f in (jnp.cos, jnp.sin)]
        return jnp.concatenate(out)

    def whole_u(s, num, r, w):
        K, k, U = len(s.po), len(s.kw), jnp.zeros((), s.real)
        if K:
            Q = s.strength(w[:K], w[K : 2 * K])
            U = s.n * (num['f'][r] * Q[:, 1:]).sum()
            if r == s.rounds and s.ramp is not None:  # log psi climbs with the order as long as that is below what the crystal has at rest
                U = U - s.n * (s.ramp[:, 0] * jnp.clip(1 - Q[:, 1] / s.ramp[:, 1], 0, None) ** 3).sum()
        if r == 0 and k:
            C, S, *spin = w[2 * K :].reshape(-1, k)
            U = U + (num['c'][s.ks] * (C**2 + S**2)).sum() / s.n
            if s.both:
                (C1, S1), c = spin, num['cs'][:, s.ks]
                U = U + (2 * c[0] * (C * C1 + S * S1) + c[1] * (C1**2 + S1**2)).sum() / s.n
        return U

    def whole_move(s, num, r, z, turn, w):
        K, k, m = len(s.po), len(s.kw), jnp.zeros(s.dim, s.real)
        if K:
            A, B, a = w[:K], w[K : 2 * K], s.po @ z
            y = s.star @ ((num['m'][r] * s.strength(A, B)[:, :3]).sum(1) / s.count) * s.along * turn[:-1]
            m = m - (y * (jnp.sin(a) * A - jnp.cos(a) * B)) @ s.po
        if r == 0 and k:
            a, (C, S, *spin) = s.kw @ z, w[2 * K :].reshape(-1, k)
            c, sn = jnp.cos(a), jnp.sin(a)
            y = num['b'][s.ks] * (sn * C - c * S)
            if s.both:
                (C1, S1), b, me = spin, num['bs'][:, s.ks], turn[-1]
                y = y + b[0] * (sn * (C1 + me * C) - c * (S1 + me * S)) + b[1] * me * (sn * C1 - c * S1)
            m = m + y @ s.kw / s.n
        return m

    def fits(s, z, r2, w):
        """how well the electrons around each electron fit the lattice that all form together (waves of the last star): the mean of c_j over the electrons j with weights (1 - (r / span)^2)^3, 1 for
        itself; without a span over the whole cell. w: the sums of `waves`"""
        K, a, last = len(s.po), z @ s.po.T, s.star[:, -1] / s.count[-1]
        c = (s.turn[:, :-1] * (jnp.cos(a) * w[:K] + jnp.sin(a) * w[K : 2 * K])) @ last
        if not s.span:
            return jnp.broadcast_to(c.mean(), (s.n,))
        W = jnp.where(s.off, jnp.clip(1 - r2 / s.span**2, 0, None) ** 3, 1.0)
        return W @ c / W.sum(1)

    def corner(s, x, down):  # where the lattice sits, from the sums of these over all electrons
        a = s.planes @ x
        return jnp.concatenate([down * jnp.sin(a), down * jnp.cos(a)])

    def place(s, w):
        return jnp.arctan2(w[: s.dim], w[s.dim :]) / (2 * np.pi) @ s.lattice

    # ---- log|psi|
    def round(s, num, r, z):
        q, top = {k: num[f'{k}{r}'] for k in 'uHVWeEBCALJNOxXYD'}, s.top[r]
        d, r2 = s.pairs(z)
        dist = jnp.sqrt(r2)
        U = jnp.where(s.off & (r2 < s.rc**2), s.pair(q['u'], dist, s.touch, r == 0), 0.0).sum() / 2
        move, short = jnp.zeros_like(z), jnp.array(False)
        if len(s.po) or (r == 0 and len(s.kw)):
            w = jax.vmap(s.waves, (None, 0, 0))(r, z, s.turn).sum(0)
            U, move = U + s.whole_u(num, r, w), jax.vmap(lambda z, t: s.whole_move(num, r, z, t, w))(z, s.turn)
        y = (s.fits(z, r2, w)[:, None] - s.mid[r, 0]) / s.mid[r, 1] if s.powers[r] else jnp.zeros((s.n, 0), s.real)
        if s.G:
            idx, d, on, like, short = s.around(z, d, r2)
            g = s.radial(jnp.sqrt(s.square(d))) * on[..., None]
            kinds = [g] if s.ch == 1 else [jnp.where(like[..., None], g, 0.0), jnp.where(like[..., None], 0.0, g)]
            f = jnp.concatenate(kinds, -1)
            ft = jnp.concatenate([a[..., : s.lr] for a in kinds], -1)
            h, v = f.sum(1) - s.zero[r][: s.G], jnp.einsum('iml,ima->ila', f, d)
            Q = jnp.einsum('iml,imt->ilt', ft, d[..., s.tri[0]] * d[..., s.tri[1]])
            a, way = jnp.zeros((s.n, 0), s.real), jnp.zeros((s.n, 0, s.dim), s.real)
            if s.M:
                a, way = s.view(d, like)
                a, way = (a * on[..., None]).sum(1) - s.zero[r][s.G :], (way * on[..., None, None]).sum(1)
            w, xi = jax.vmap(lambda y, *F: s.own(s.at(q, y), top, *F))(y, h, v, Q, a, way)
            t = jnp.einsum('jml,jlc->jmc', f, jax.vmap(lambda y, *F: s.told(s.at(q, y), *F))(y, h, v))  # electron j to its neighbour m, whose separation from j is -d
            D = s.dim
            told = t[..., 1 : 1 + D] - (t[..., 0] - sum(t[..., 1 + D + k] * d[..., k] for k in range(D)))[..., None] * d
            xi = xi + (told.sum(0) if s.dense else jnp.zeros_like(z).at[idx].add(told))
            U, move = U + w.sum(), move + s.limit(xi, top)
        return U, move, short

    def climb(s, num, x, push=None):
        """U, the coordinates in the orbitals, if a list was too short, the coordinates before every round. push: added after every round and at the end, for derivatives over them"""
        z, U, short, past = x, 0.0, jnp.array(False), []
        for r in range(s.rounds):
            past.append(z)
            u, move, bad = s.round(num, r, z)
            z, U, short = z + move, U + u, short | bad
            if push is not None:
                z = z + push[r]
        past.append(z)
        if len(s.po):
            U = U + s.whole_u(num, s.rounds, jax.vmap(s.waves, (None, 0, 0))(s.rounds, z, s.turn).sum(0))
        if s.lattice is not None:
            z = z - s.place(jax.vmap(s.corner)(x, s.down).sum(0))
        if push is not None:
            z = z + push[s.rounds]
        return U, z, short, past

    def shares(s, num, part):  # weights of the waves in the orbitals
        t = num['t'].astype(s.det)
        return part[4] * (part[5] @ jnp.append(t, 1 - t.sum()))

    def phases(s, part, z):  # electron, orbital, wave
        lo, hi, q, phase, *_ = part
        return (z[lo:hi].astype(s.det) @ q.T).reshape(hi - lo, *phase.shape) + phase

    def matrix(s, num, det, z, S=None):  # orbitals of one determinant: electron, orbital
        return jnp.concatenate([(jnp.cos(s.phases(part, z)) * s.shares(num, part) * s.smear(part, S)).sum(-1) for part in det[2]])

    # Second order (`P2`), all at the last coordinates: W_ij, a tensor for each pair, moves two electrons together, S_i, one for each electron, moves one electron twice. S multiplies the wave q
    # in the row of electron i by exp(-(q.S_i.q - its mean over the filled waves) / 2)
    def fields(s, num, z):
        z, P, (far, width) = z.astype(s.det), num['P2'].astype(s.det), s.second
        d, r2 = s.pairs(z)
        g = jnp.where(s.off, jnp.clip(1 - (r2 / far**2) ** 3, 0, None), 0.0)[..., None] ** 3 * jnp.exp(-r2[..., None] / (2 * width**2))
        f = jnp.where(s.touch[..., None], g @ P[0].T, g @ P[-1].T)[..., None, None]
        one, dd = jnp.eye(s.dim, dtype=s.det), d[..., None] * d[..., None, :]
        return f[:, :, 0] * one + f[:, :, 1] * dd, (f[:, :, 2] * one + f[:, :, 3] * dd).sum(1)

    def smear(s, part, S, waves=None):  # (electron, *waves); the first wave of an orbital is a filled one
        if S is None:
            return 1.0
        q = part[2].reshape(*part[3].shape, s.dim)
        low, q = q[:, 0], q if waves is None else waves
        return jnp.exp(-jnp.tensordot(S[part[0] : part[1]], q[..., None] * q[..., None, :] - low.T @ low / len(low), ((1, 2), (-2, -1))) / 2)

    def pairs_moved(s, num, inv, z, W, S):  # 1/2 sum over i != j of W_ij,ab (b_ia b_jb - B_a,ij B_b,ji), B_a = (d_a rows) inverse, zero between two determinants, b its diagonal
        out, b = 0.0, []
        for (lo, hi, parts), M in zip(s.dets, inv):
            D = [-jnp.einsum('iow,owa->aio', jnp.sin(s.phases(p, z)) * s.shares(num, p) * s.smear(p, S), p[2].reshape(*p[3].shape, s.dim)) for p in parts]
            B = jnp.concatenate(D, 1) @ M
            out, b = out - jnp.einsum('ijab,aij,bji->', W[lo:hi, lo:hi], B, B), b + [jnp.einsum('aii->ia', B)]
        b = jnp.concatenate(b)
        return (out + jnp.einsum('ijab,ia,jb->', W, b, b)) / 2

    def lifted(s, M, l, y, smear=1.0):
        """for each kind of lift and transfer the sum over the lifts of one spin, from the inverse M (wave, electron): real and imaginary part"""
        E = jnp.concatenate([M[:1] + 0j, (M[1::2] - 1j * M[2::2]) / 2, (M[1::2] + 1j * M[2::2]) / 2])
        f = jnp.exp(1j * (l['K'] @ y.T)) * smear
        r = (f @ E.T)[l['a'], l['i']]
        r = jnp.real(r) + 1j * l['s'] * jnp.imag(r)
        return E, f, jax.vmap(lambda w: jax.ops.segment_sum(w * r, l['q'], s.nq))(l['w'])

    def lifts(s, num, inv, z, W, S):  # sum over all lifts of two electrons of opposite spin
        P = [s.lifted(M, l, z[lo:hi].astype(s.det), 1.0 if S is None else s.smear(parts[0], S, l['K']).T)[2] for M, l, (lo, hi, parts) in zip(inv, s.lift, s.dets)]
        return ((num['cq'].astype(s.det) @ s.Fs) * jnp.real(P[0] * jnp.conj(P[1]))).sum()

    def last(s, num, z):
        """sign and log|value| of the determinants and of the factor (1 + x) at the coordinates z; x: what two electrons do together. A new term of that kind is added to `more`, and to
        `last_lap` (README, "A new term at the determinants")"""
        sign, val, inv = 1.0, 0.0, []  # inv: for each determinant (orbital, electron)
        W, S = s.fields(num, z) if s.second else (None, None)
        more = ([s.lifts] if s.lift else []) + ([s.pairs_moved] if s.second else [])
        for det in s.dets:
            t = (solved if more or not s.closed else logdet)(s.matrix(num, det, z, S))
            sign, val, inv = sign * t[0], val + t[1], inv + list(t[2:])
        if more:
            x = 1 + sum(f(num, inv, z, W, S) for f in more)
            sign, val = sign * jnp.sign(x), val + jnp.log(jnp.abs(x))
        return sign, val

    def log(s, num, x, push=None):
        """log|psi|, (sign, whether a list of neighbours was too short)"""
        U, z, short, past = s.climb(num, x, push)
        sign, val = s.last(num, z)
        return (U + val).astype(s.det), (sign, short, past)

    def sums(s, num, x):
        """the scalar sums of every round, h and those over the lattice, without their means taken off: (round, electron, sum)"""
        out = []
        for z in s.climb(num, x)[3][:-1]:
            _, d, on, like, _ = s.around(z, *s.pairs(z))
            g = s.radial(jnp.sqrt(s.square(d)))
            kinds = [g] if s.ch == 1 else [jnp.where(like[..., None], g, 0.0), jnp.where(like[..., None], 0.0, g)]
            out.append((jnp.concatenate(kinds + ([s.view(d, like)[0]] if s.M else []), -1) * on[..., None]).sum(1))
        return jnp.stack(out)

    def orders(s, num, x):
        """the order around every electron in every round: (round, electron)"""
        out = []
        for r, z in enumerate(s.climb(num, x)[3][:-1]):
            out.append(s.fits(z, s.pairs(z)[1], jax.vmap(s.waves, (None, 0, 0))(r, z, s.turn).sum(0)))
        return jnp.stack(out)

    def slope(s, num, x):  # with the gradient over the positions in units of rs
        (val, (sign, short, _)), g = jax.value_and_grad(s.log, 1, has_aux=True)(num, x)
        return val, sign, short, g

    def scores(s, num, x):  # derivatives over the numbers as one vector
        g, (_, short, _) = jax.grad(s.log, has_aux=True)(num, x)
        return jnp.concatenate([g[k].ravel() for k in s.names]), short

    # ---- local energy
    def potential(s, x):
        """Ewald sum in units of 1 / rs"""
        _, r2 = s.pairs(x)
        r = jnp.sqrt(r2)
        a = 2 * np.pi * x / s.box
        t = sum(a[:, c, None] * s.gi[:, c] for c in range(s.dim))
        C, S = jnp.cos(t).sum(0), jnp.sin(t).sum(0)
        return jnp.where(s.off, erfc(s.kap * r) / r, 0.0).sum(dtype=jnp.float64) / 2 + (s.gw * (C**2 + S**2)).sum(dtype=jnp.float64) + s.own_e

    def round_lap(s, num, r, z, l, J):
        """tr[P Hessian(U + l.M)] of round r at z, and d(moved coordinates)/dx. J (n, dim, n dim) = dz/dx, None for 1"""
        n, D, N, top = s.n, s.dim, s.n * s.dim, s.top[r]
        q, gated = {k: num[f'{k}{r}'] for k in 'uHVWeEBCALJNOxXYD'}, s.powers[r] > 0  # gated: the numbers of the moves depend on the order around each electron
        P = None if J is None else (J.reshape(N, N) @ J.reshape(N, N).T).reshape(n, D, n, D)
        one = jnp.eye(D, dtype=s.real)
        diag = jnp.broadcast_to(one, (n, D, D)) if P is None else P[np.arange(n), :, np.arange(n)]
        d, r2 = s.pairs(z)
        # the pair function: K = P_ii + P_jj - P_ij - P_ji for every pair
        dist, on = jnp.sqrt(r2), s.off & (r2 < s.rc**2)
        f = lambda x: s._pair(q['u'], x, s.touch, r == 0)
        f1 = lambda x: jax.jvp(f, (x,), (jnp.ones_like(x),))[1]
        u1, u2 = jax.jvp(f1, (dist,), (jnp.ones_like(dist),))
        if P is None:
            tr, dKd = 2.0 * D, 2 * r2
        else:
            tr0 = jnp.einsum('iaa->i', diag)
            tr = tr0[:, None] + tr0 - 2 * jnp.einsum('iaja->ij', P)
            dKd = 2 * (jnp.einsum('ija,iab,ijb->ij', d, diag, d) - jnp.einsum('ija,iajb,ijb->ij', d, P, d))
            dKd = (dKd + dKd.T) / 2
        lap = jnp.where(on, u1 / dist * (tr - dKd / r2) + u2 * dKd / r2, 0.0).sum() / 2
        new = 0.0
        # sums over the whole cell
        if len(s.po) or (r == 0 and len(s.kw)):
            w, dw = jax.vmap(s.waves, (None, 0, 0))(r, z, s.turn), jax.vmap(jax.jacfwd(s.waves, 1), (None, 0, 0))(r, z, s.turn)
            w = w.sum(0)  # dw: electron, sum, component
            f = lambda z, w: s.whole_u(num, r, w) + (l * jax.vmap(lambda z, t: s.whole_move(num, r, z, t, w))(z, s.turn)).sum()
            rho = jax.grad(f, 1)(z, w)
            alone = lambda z, t, l: l @ s.whole_move(num, r, z, t, w) + rho @ s.waves(r, z, t)
            lap = lap + (jax.vmap(jax.hessian(alone))(z, s.turn, l) * diag).sum()
            W = jnp.swapaxes(dw, 0, 1).reshape(len(w), N)  # gradient of every sum over z, then over x
            WJ = W if J is None else W @ J.reshape(N, N)
            PW = WJ.T if J is None else J.reshape(N, N) @ WJ.T
            lap = lap + 2 * (jax.jacfwd(jax.grad(f), 1)(z, w).reshape(N, -1) * PW).sum() + (jax.hessian(f, 1)(z, w) * (WJ @ WJ.T)).sum()
            m = lambda z, t, w: s.whole_move(num, r, z, t, w)
            a, b = jax.vmap(jax.jacfwd(m), (0, 0, None))(z, s.turn, w), jax.vmap(jax.jacfwd(m, 2), (0, 0, None))(z, s.turn, w)
            new = (b.reshape(N, -1) @ WJ).reshape(n, D, N) + (a[:, :, None, :] * jnp.eye(n, dtype=s.real)[:, None, :, None]).reshape(n, D, N) if J is None else (b.reshape(N, -1) @ WJ).reshape(n, D, N) + a @ J
        if gated:
            y, dy, Pdy, y_lap = s.fits_lap(r, z, d, r2, w, W, PW, P, diag, tr, dKd)
        if s.G:
            G, L, ch, gr, lr, (iu, ju) = s.G, s.L, s.ch, s.gr, s.lr, s.tri
            idx, d, on, like, _ = s.around(z, d, r2)
            M, every, on = s.slots, np.arange(n), on[..., None]
            me = every if s.dense else np.zeros(n, int)
            dist, ones = jnp.sqrt((d**2).sum(-1)), jnp.ones((n, s.slots), s.real)
            f1 = lambda x: jax.jvp(s._radial, (x,), (ones,))[1]
            g1, g2 = jax.jvp(f1, (dist,), (ones,))
            g, g1 = s._radial(dist) * on, g1 / dist[..., None] * on  # g and g'/r
            g2 = (g2 * on - g1) / dist[..., None] ** 2  # (g'' - g'/r) / r^2
            split = lambda a: a if ch == 1 else jnp.concatenate([jnp.where(like[..., None], a, 0.0), jnp.where(like[..., None], 0.0, a)], -1)
            gk, gd, gt, gdt = split(g), split(g1), split(g[..., :lr]), split(g1[..., :lr])
            dd = d[..., iu] * d[..., ju]
            h, v, Q = gk.sum(1) - s.zero[r][:G], jnp.einsum('iml,ima->ila', gk, d), jnp.einsum('iml,imt->ilt', gt, dd)
            F = [h, v.reshape(n, -1), Q.reshape(n, -1)]
            # derivatives of the sums over the coordinates of the neighbours, and of the electron itself
            x = d[:, :, None]
            R = [gd[..., None] * x, (gd[..., None, None] * x[..., None] * x[:, :, None] + gk[..., None, None] * one).reshape(n, M, -1, D)]
            R += [(gdt[..., None, None] * dd[:, :, None, :, None] * x[:, :, None] + gt[..., None, None] * (d[..., ju, None] * one[iu] + d[..., iu, None] * one[ju])[:, :, None]).reshape(n, M, -1, D)]
            if s.M:
                look = lambda d, like: jnp.concatenate([a.ravel() for a in s.view(d, like)])
                twice = lambda f: jax.vmap(jax.vmap(f))
                F += [(twice(look)(d, jnp.asarray(like)) * on).sum(1) - jnp.concatenate([s.zero[r][G:], jnp.zeros(s.M * D, s.real)])]
                R += [twice(jax.jacfwd(look))(d, jnp.asarray(like)) * on[..., None]]
            F, R = jnp.concatenate(F, 1), jnp.concatenate(R, 2)  # electron, neighbour, sum, component
            nf = F.shape[1]
            F = jnp.concatenate([F, y], 1) if gated else F  # last the order around the electron, whose derivatives are not in R
            R = (-R).at[every, me].add(R.sum(1))
            Rf = jnp.swapaxes(R, 1, 2).reshape(n, nf, M * D)
            own = lambda F: s.own(s.at(q, F[nf:]), top, *s.apart(F))
            says = lambda F: s.told(s.at(q, F[nf:]), F[:G], F[G : G * (1 + D)].reshape(G, D))
            xi1 = jax.vmap(jax.jacfwd(lambda F: own(F)[1]))(F)
            e = -d  # separation of neighbour m from electron i (row) that tells it something

            def tellings(S):  # what the neighbours are told when the electrons say S, and its derivative over the separation
                Sh, SA, SL = S[..., 0], S[..., 1 : 1 + D], S[..., 1 + D :]
                tell = Sh[:, None] + jnp.einsum('jla,jma->jml', SL, e)
                y0, yA = (gk * tell).sum(-1), jnp.einsum('jml,jla->jma', gk, SA)
                tilt = y0[..., None, None] * one + e[..., None] * (jnp.einsum('jml,jml->jm', gd, tell)[..., None] * e + jnp.einsum('jml,jlf->jmf', gk, SL))[:, :, None]
                return y0[..., None] * e + yA, tilt + jnp.einsum('jml,jlc->jmc', gd, SA)[..., None] * e[:, :, None]

            S = jax.vmap(says)(F)
            told, tilt = tellings(S)
            heard = told.sum(0) if s.dense else jnp.zeros_like(z).at[idx].add(told)
            xi = jax.vmap(lambda F: own(F)[1])(F) + heard
            lim = lambda x, l: l @ s.limit(x, top)
            mu, bend, stretch = jax.vmap(jax.grad(lim))(xi, l), jax.vmap(jax.hessian(lim))(xi, l), jax.vmap(jax.jacfwd(lambda x: s.limit(x, top)))(xi)
            mum = mu[idx]
            a = (mum * e).sum(-1)
            # what U and l.M gain with the sums of one electron; t: with what it says. That is linear in the sums, so it bends only if its numbers depend on the order
            t = jnp.concatenate([jnp.einsum('jm,jml->jl', a, gk)[..., None], jnp.einsum('jma,jml->jla', mum, gk), jnp.einsum('jm,jma,jml->jla', a, e, gk)], 2)
            alone = lambda F, mu: (lambda w, x: w + mu @ x)(*own(F))
            part = lambda F, mu, t: alone(F, mu) + (t * says(F)).sum()
            beta, curve = jax.vmap(jax.grad(part))(F, mu, t), jax.vmap(jax.hessian(part))(F, mu, t) if gated else jax.vmap(jax.hessian(alone))(F, mu)
            bh, bv, bQ = beta[:, :G], beta[:, G : G * (1 + D)].reshape(n, G, D), beta[:, G * (1 + D) : G * (1 + D) + L * len(iu)].reshape(n, L, -1)
            # second derivatives over every separation of g(r) (a0 + b0.d + d.c0.d)
            pick = lambda x, k: x[:, None] if ch == 1 else jnp.where(like.reshape(n, M, *[1] * (x.ndim - 1)), x[:, None, :k], x[:, None, k:])
            near = S[idx] if ch == 1 else jnp.where(like[..., None, None], S[idx][:, :, :gr], S[idx][:, :, gr:])
            a0 = pick(bh, gr) + jnp.einsum('ia,imla->iml', mu, near[..., 1 : 1 + D])
            b0 = pick(bv, gr) + near[..., :1] * mu[:, None, None]
            cd = jnp.einsum('ia,iml->imla', mu, jnp.einsum('imlb,imb->iml', near[..., 1 + D :], d)) + near[..., 1 + D :] * (d @ mu[..., None])[:, :, None]  # 2 c0 d
            half = pick((bQ / s.twice)[:, :, s.sym], lr)  # the part of c0 from the tensors
            cd = cd.at[:, :, :lr].add(2 * jnp.einsum('imlab,imb->imla', half, d)) if lr else cd
            p0 = a0 + ((b0 + cd / 2) * d[:, :, None]).sum(-1)
            if P is None:
                Kd, tr, K = 2 * d, 2.0 * D, 2 * jnp.broadcast_to(one, (n, M, D, D))
            else:
                Pij = P[every[:, None], :, idx]  # electron, neighbour, component, component
                K = diag[:, None] + diag[idx] - Pij - jnp.swapaxes(Pij, 2, 3)
                Kd, tr = (K @ d[..., None])[..., 0], jnp.einsum('imaa->im', K)
            dKd = (d * Kd).sum(-1)
            cK = 2 * jnp.einsum('ia,imlb,imab->iml', mu, near[..., 1 + D :], K)  # 2 tr c0 K
            cK = cK.at[:, :, :lr].add(2 * jnp.einsum('imlab,imab->iml', half, K)) if lr else cK
            lap = lap + (p0 * (g1 * (tr if P is None else tr[..., None]) + g2 * dKd[..., None]) + 2 * g1 * ((b0 + cd) * Kd[:, :, None]).sum(-1) + g * cK).sum()
            if s.M:
                H = jax.vmap(jax.vmap(jax.hessian(lambda d, like, b: b @ look(d, like)), (0, 0, None)))(d, jnp.asarray(like), beta[:, nf - s.M * (1 + D) : nf])
                lap = lap + (H * K * on[..., None]).sum()
            say, lm = [q[k] for k in 'CAL'], 'lm'
            if gated:  # numbers of their own for every electron
                own_q = jax.vmap(lambda y: s.at(q, y))(y)
                say, lm = [own_q[k] for k in 'CAL'], 'jlm'

            def tells(X, who):  # of the rows X (electron, sum, anything) of h and v those of what the electrons `who` say
                h, v = X[:, :G], X[:, G : G * (1 + D)].reshape(len(X), G, D, -1)
                return [jnp.einsum(f'{lm},{f}', c[who] if gated else c, x) for c, x, f in zip(say, (h, v, v), ('jmx->jlx', 'jmax->jlax', 'jmax->jlax'))]

            def crossed(Y, who, me, e, a, mum, gk, gd):  # the separation of a pair and the sums of the electron that tells
                k = len(Y)
                Yh, YA, YL = (t.reshape(*t.shape[:-1], M, D) for t in tells(Y, who))
                i = np.arange(k)
                Yh, YA, YL = Yh - Yh[i, :, me][:, :, None], YA - YA[i, :, :, me][:, :, :, None], YL - YL[i, :, :, me][:, :, :, None]
                y = Yh + jnp.einsum('kma,klamf->klmf', e, YL)
                t = a[:, None, :, None] * y + jnp.einsum('kma,klamf->klmf', mum, YA)
                t = jnp.einsum('kml,klmf->kmf', gd, t) * e + jnp.einsum('kml,klmf->kmf', gk, y) * mum
                return 2 * t.sum() + 2 * jnp.einsum('kml,km,klfmf->', gk, a, YL)

            mine = xi1[..., :nf] @ Rf  # electron, component, slot and component
            if s.dense:
                Y = Rf if P is None else (Rf.reshape(n * nf, N) @ P.reshape(N, N)).reshape(n, nf, N)
                lap = lap + ((Y @ jnp.swapaxes(Rf, 1, 2)) * curve[:, :nf, :nf]).sum() + crossed(Y, every, me, e, a, mum, gk, gd)
                Xh, XA, XL = tells(Rf, every)
                ge = jnp.concatenate([gk[..., None], gk[..., None] * e[:, :, None]], -1)  # teller, neighbour, function, 1 or component
                T = jnp.einsum('jmlb,jmc->mcjlb', ge, e).reshape(N, -1) @ jnp.concatenate([Xh[:, :, None], XL], 2).reshape(-1, N)
                T = T + (jnp.swapaxes(gk, 0, 1).reshape(n, -1) @ XA.reshape(n * G, D * N)).reshape(N, N)
                T = T.reshape(n, D, n, D) + mine.reshape(n, D, n, D)
                T = T.at[every, :, every].add(tilt.sum(0)) - jnp.transpose(tilt, (1, 2, 0, 3))
            else:
                size = min(n, s.piece)
                parts = -(-n // size)
                who = np.arange(parts * size).reshape(parts, size)
                real, who = (who < n).astype(s.real), np.minimum(who, n - 1)

                def one_piece(c, w):
                    T, lap = c
                    who, real = w
                    X, ix, k = Rf[who] * real[:, None, None], idx[who], size
                    Y = X if P is None else X @ jnp.swapaxes(P[ix[:, :, None], :, ix[:, None, :]], 2, 3).reshape(k, M * D, M * D)
                    lap = lap + ((Y @ jnp.swapaxes(X, 1, 2)) * curve[who, :nf, :nf]).sum() + crossed(Y, who, np.zeros(k, int), e[who], a[who], mum[who], gk[who], gd[who])
                    Xh, XA, XL = tells(X, who)
                    g, x = gk[who], e[who]
                    block = (jnp.concatenate([g[..., None], g[..., None] * x[:, :, None]], -1).reshape(k, M, -1) @ jnp.concatenate([Xh[:, :, None], XL], 2).reshape(k, -1, M * D))[:, :, None] * x[..., None]
                    block = (block + (g @ XA.reshape(k, G, -1)).reshape(k, M, D, M * D)).reshape(k, M, D, M, D)
                    return (T.at[ix[:, :, None], ix[:, None, :]].add(jnp.swapaxes(block, 2, 3)), lap), None

                (T, lap), _ = lax.scan(one_piece, (jnp.zeros((n, n, D, D), s.real), lap), (jnp.asarray(who), jnp.asarray(real)))
                T = T.at[every[:, None], idx].add(jnp.swapaxes(mine.reshape(n, D, M, D), 1, 2)).at[idx, idx].add(tilt).at[idx, every[:, None]].add(-tilt)
                T = jnp.swapaxes(T, 1, 2)
            if gated:  # the order y_i of an electron depends on all of them: dy its derivatives (electron, coordinate), Pdy = P dy^T
                told1, tilt1 = tellings(jax.vmap(lambda F: jax.jvp(says, (F,), (jnp.zeros_like(F).at[nf].set(1),))[1])(F))  # what they gain with y
                to = jnp.einsum('jma,jmab->jmb', mum, tilt1)
                to = ((curve[:, nf, None, :nf] @ Rf).reshape(n, M, D) + to).at[every, me].add(-to.sum(1))
                lap = lap + 2 * (to * Pdy.reshape(n, D, n)[idx, :, every[:, None]]).sum() + (curve[:, nf, nf] * (dy * Pdy.T).sum(1)).sum() + y_lap(beta[:, nf])
                H = jnp.zeros((n, D, n), s.real).at[idx, :, every[:, None]].add(told1).at[every, :, every].add(xi1[..., nf])
                T = T + (H.reshape(N, n) @ dy).reshape(n, D, n, D)
            X = T.reshape(n, D, N) if J is None else (T.reshape(N, N) @ J.reshape(N, N)).reshape(n, D, N)
            lap = lap + (bend * (X @ jnp.swapaxes(X, 1, 2))).sum()
            new = new + stretch @ X
        return lap, (jnp.eye(N, dtype=s.real).reshape(n, D, N) if J is None else J) + new

    def fits_lap(s, r, z, d, r2, w, W, PW, P, diag, tr, dKd):
        """the order y around every electron in round r (n, 1), its derivatives (electron, coordinate), P times them (coordinate, electron), and the function beta -> sum_i beta_i tr[P Hessian(y_i)].
        s_i = sum_j V_ij c_j / D_i, D_i = sum_j V_ij, so D_i Hessian(s_i) = sum_j Hessian(V_ij (c_j - s_i)) - (grad s_i grad D_i + grad D_i grad s_i) with s_i held in the sum. w, W, PW: the sums of
        `waves`, their derivatives, P times these; tr, dKd: of all pairs as for the pair function"""
        n, D, N, K, G, last, unit = s.n, s.dim, s.n * s.dim, len(s.po), s.po, s.star[:, -1] / s.count[-1], s.mid[r, 1]
        a, i, up = z @ G.T, np.arange(n), s.turn[:, :-1]
        C, S, A, B = up * jnp.cos(a), up * jnp.sin(a), w[:K] * last, w[K : 2 * K] * last
        c, t, over = C @ A + S @ B, (C * B - S * A) @ G, jnp.concatenate([C, S], 1) * jnp.tile(last, 2)  # c_j, its derivatives over the place of electron j and over the sums w
        V, V1, V2 = jnp.ones((n, n), s.real), jnp.zeros((n, n), s.real), 0.0
        if s.span:
            u = jnp.where(s.off, jnp.clip(1 - r2 / s.span**2, 0, None), 0.0)
            V, V1, V2 = jnp.where(s.off, u**3, 1.0), -6 / s.span**2 * u**2, 24 / s.span**4 * u  # V, V'/r, (V'' - V'/r) / r^2
        size = V.sum(1)
        f = V @ c / size
        V0, X = V / size[:, None], (V1 * (c - f[:, None]) / size[:, None])[..., None] * d
        dy = ((V0 @ over) @ W[: 2 * K]).reshape(n, n, D) + V0[..., None] * t - X
        dy = dy.at[i, i].add(X.sum(1)).reshape(n, N) / unit
        Pdy = dy.T if P is None else P.reshape(N, N) @ dy.T
        PW = PW[:, : 2 * K]

        def lap(beta):
            b = beta / size / unit
            side = lambda Y: (V1 * (d * (Y[i, i][:, None] - Y)).sum(-1)).sum(1)  # sum_j grad V_ij . Y_i for fields Y (i, electron, component)
            back = (over @ PW.T).reshape(n, n, D)  # P grad c_j
            back = back.at[i, i].add(t) if P is None else back + jnp.einsum('jamb,mb->mja', P, t)
            out = (b[:, None] * (c - f[:, None]) * (V1 * tr + V2 * dKd)).sum() + 2 * (b[:, None] * V1 * (d * (jnp.swapaxes(back, 0, 1) - back[i, i])).sum(-1)).sum()
            out = out - 2 * unit * (b * side(Pdy.T.reshape(n, n, D))).sum()
            # sum_j e_j c_j as a function of the sums over all electrons
            e, gPg = b @ V, jnp.einsum('ka,jab,kb->jk', G, diag, G)
            Pg = jnp.einsum('jak,ka->jk', PW.reshape(n, D, 2 * K), jnp.tile(G, (2, 1)))
            out = out - (gPg * (e[:, None] * (C * A + S * B) + (C * (e @ C) + S * (e @ S)) * last / n)).sum()
            return out + 2 * (e[:, None] * last * (C * Pg[:, K:] - S * Pg[:, :K])).sum()

        return (f[:, None] - s.mid[r, 0]) / unit, dy, Pdy, lap

    def sums_lap(s, f, waves, z, turn, J):
        """tr[P Hessian] of a function f of the sums of `waves` over all electrons"""
        n, D, N = s.n, s.dim, s.n * s.dim
        w, dw = jax.vmap(waves)(z, turn).sum(0), jax.vmap(jax.jacfwd(waves))(z, turn)
        rho = jax.grad(f)(w)
        H = jax.vmap(jax.hessian(lambda z, t: rho @ waves(z, t)))(z, turn)
        W = jnp.swapaxes(dw, 0, 1).reshape(len(w), N)
        if J is None:
            return jnp.einsum('iaa->', H) + (jax.hessian(f)(w) * (W @ W.T)).sum(), w, W
        W = W @ J.reshape(N, N)
        return (H * (J @ jnp.swapaxes(J, 1, 2))).sum() + (jax.hessian(f)(w) * (W @ W.T)).sum(), w, W

    def last_lap(s, num, z, J):
        """tr[P Hessian] of the determinants and of the factor (1 + x)"""
        if not s.closed:
            return s.trace(lambda z: s.last(num, z)[1], z, J)
        N, D, lap, keep = s.n * s.dim, s.dim, 0.0, []
        for lo, hi, parts in s.dets:
            m, rows = hi - lo, []
            for part in parts:
                a, c, q = s.phases(part, z), s.shares(num, part), part[2].reshape(*part[3].shape, D)
                Js = J[part[0] : part[1]]
                own = (Js @ jnp.swapaxes(Js, 1, 2)).astype(s.det)  # P of each electron with itself
                C, S = jnp.cos(a) * c, jnp.sin(a) * c
                rows.append((C.sum(-1), jnp.stack([-(S * q[..., e]).sum(-1) for e in range(D)]), -(C * jnp.einsum('jwa,iab,jwb->ijw', q, own, q)).sum(-1)))
            A, slope, bend = (jnp.concatenate(v, k) for v, k in zip(zip(*rows), (0, 1, 0)))  # electron, orbital: values, derivatives (component first), second derivatives along P
            M = _inverse(*_lu(A)[:2])  # orbital, electron
            wt = slope @ M  # component, electron, electron
            Js = J[lo:hi].reshape(m * D, N)
            P = (Js @ Js.T).reshape(m, D, m, D)
            Wt = wt.astype(s.real)
            lap = lap + (bend * M.T).sum() - jnp.einsum('aij,bji,iajb->', Wt, Wt, P)
            keep.append((M, wt, P, z[lo:hi].astype(s.det), bend, own))
        if s.lift:
            lap = lap + s.lifts_lap(num, keep, J)
        return lap

    def trace(s, f, z, J):
        """tr[J J^T Hessian of f(z)] from one second derivative along every column of J: for terms that have no formula of their own yet. As many backward passes through f as there are coordinates"""
        g = jax.grad(f)
        along = lambda v: (jax.grad(lambda z: (g(z) * v).sum())(z) * v).sum(dtype=jnp.float64)
        return lax.map(along, J.reshape(-1, s.n * s.dim).T.reshape(-1, s.n, s.dim), batch_size=s.piece).sum()

    def lifts_lap(s, num, keep, J):
        N, D, K = s.n * s.dim, s.dim, len(LIFT_B)
        amp = num['cq'].astype(s.det) @ s.Fs
        E, f, P = zip(*[s.lifted(k[0], l, k[3]) for k, l in zip(keep, s.lift)])
        x, total, slopes, grads = 1 + (amp * jnp.real(P[0] * jnp.conj(P[1]))).sum(), 0.0, [], []
        for (M, wt, G, y, bend, own), l, e, g, other in zip(keep, s.lift, E, f, P[::-1]):
            m, k = len(y), l['K']
            # x changes by Re sum T dr, r the lifted amplitudes; V = T e
            T = jnp.zeros((len(k), m), e.dtype).at[l['a'], l['i']].add(sum(l['w'][b] * (amp[b][l['q']] * (jnp.real(other[b])[l['q']] - 1j * l['s'] * jnp.imag(other[b])[l['q']])) for b in range(K)))
            V = T @ e
            Z = jnp.real(g.T @ V)  # electron, electron
            grad = jnp.stack([jnp.real((1j * k[:, b, None] * g * V).sum(0)) - (Z.T * wt[b]).sum(1) for b in range(D)])
            grads.append(grad)
            # both derivatives over electrons of this spin
            kPk = jnp.einsum('ka,iab,kb->ki', k, own, k)
            total = total - (kPk * jnp.real(g * V)).sum()
            iZ = Z.T @ M.T  # electron i, orbital j: sum_k Z_ki M_jk
            total = total - (bend * iZ).sum()
            S1 = jnp.stack([jnp.real((1j * k[:, b, None] * g).T @ V) - wt[b] @ Z for b in range(D)])
            total = total - 2 * jnp.einsum('iajb,bji,aij->', G.astype(s.det), wt, S1)
            # derivatives of the sums P over the electrons
            Rk = jnp.stack([1j * k[:, b, None] * g - g @ wt[b].T for b in range(D)], -1)  # wave, electron, component
            t = (e[l['i'], :, None] * Rk[l['a']]).reshape(len(l['a']), -1)
            t = jnp.real(t) + 1j * l['s'][:, None] * jnp.imag(t)
            slopes.append(jax.vmap(lambda w: jax.ops.segment_sum(w[:, None] * t, l['q'], s.nq))(l['w']).reshape(K * s.nq, m * D))
        (l0, h0, _), (l1, h1, _) = s.dets
        G = (J[l0:h0].reshape(-1, N) @ J[l1:h1].reshape(-1, N).T).astype(s.det)
        A = amp.ravel()[:, None]
        for part in (jnp.real, jnp.imag):
            total = total + 2 * ((part(slopes[0]) @ G) * (A * part(slopes[1]))).sum()
        gx = jnp.concatenate([g.T.ravel() for g in grads]).astype(s.real) @ J.reshape(N, N)
        return total / x - (gx**2).sum() / x**2

    def energy(s, num, x):
        """local energy in Ha, log|psi|, sign, Laplacian and squared gradient of log|psi| in units of rs, whether a list was too short"""
        push = [jnp.zeros_like(x) for _ in range(s.rounds + 1)]
        (val, (sign, short, past)), (g, l) = jax.value_and_grad(s.log, (1, 2), has_aux=True)(num, x, push)
        lap, J = jnp.zeros((), jnp.float64), None
        for r in range(s.rounds):
            a, J = s.round_lap(num, r, past[r], l[r], J)
            lap = lap + a
        if len(s.po):
            lap = lap + s.sums_lap(lambda w: s.whole_u(num, s.rounds, w), lambda z, t: s.waves(s.rounds, z, t), past[-1], s.turn, J)[0]
        z = past[-1]
        if s.lattice is not None:
            F = l[-1].sum(0)
            a, w, W = s.sums_lap(lambda w: -F @ s.place(w), s.corner, x, s.down, None)
            lap, z, J = lap + a, z - s.place(w), J - (jax.jacfwd(s.place)(w) @ W)
        lap = lap + s.last_lap(num, z, J)
        g2 = (g**2).sum(dtype=jnp.float64)
        return -0.5 * (lap + g2) / s.rs**2 + s.potential(x) / s.rs, val, sign, lap, g2, short

    # ---- moves of all electrons
    def drift(s, g, tau, cap):  # tau / rs^2 times the gradient, no electron further than cap
        v = tau * g
        return v / jnp.sqrt(1 + (v**2).sum(-1, keepdims=True) / cap**2)

    def walk(s, num, x, key, tau, moves, drift=True, cap=0.5, given=None):
        """`moves` moves of one walker with spread sqrt(tau) (tau in rs^2); new positions, log|psi|, sign, share accepted, whether a list was too short. given: normal numbers (moves, n, dim) and
        uniform ones (moves,) in place of those made from the key (moves_check.py)"""
        tau = jnp.asarray(tau, s.real)
        step = jnp.sqrt(tau)

        def look(x):
            if drift:
                l, sg, short, g = s.slope(num, x)
                return l, sg, short, s.drift(g, tau, cap)
            l, (sg, short, _) = s.log(num, x)
            return l, sg, short, jnp.zeros_like(x)

        def draw(key):
            a, b = jax.random.split(key)
            return jax.random.normal(a, x.shape, s.real), jax.random.uniform(b, (), s.det)

        def move(c, r):
            x, l, sg, v, short = c
            e, u = draw(r) if given is None else r
            y = x + v + step * e
            y = y - s.box * jnp.floor(y / s.box)  # psi has the period of the box; single precision wants small numbers
            l2, sg2, bad, v2 = look(y)
            back = (x + v + step * e) - x + v2
            q = ((e**2).sum() - ((back / step) ** 2).sum()) / 2 if drift else 0.0
            ok = jnp.isfinite(l2) & (jnp.log(u) < 2 * (l2 - l) + q) & ~bad
            pick = lambda p, q: jnp.where(ok, p, q)
            return (pick(y, x), pick(l2, l), pick(sg2, sg), pick(v2, v), short | bad), ok

        l, sg, short, v = look(x)
        (x, l, sg, v, short), ok = lax.scan(move, (x, l, sg, v, short), jax.random.split(key, moves) if given is None else given)
        return x, l, sg, ok.mean(dtype=jnp.float32), short


def many(f, size):
    """f(first, *arrays) for every row of the arrays, `size` rows at a time"""

    def g(first, *a):
        n = len(a[0])
        if n <= size:
            return jax.vmap(lambda *b: f(first, *b))(*a)
        return lax.map(lambda b: f(first, *b), a, batch_size=size)

    return g
