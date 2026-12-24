"""3D electron gas in a cube (Gamma point, balanced closed shells): a Slater-Jastrow-backflow state with correlated two-electron excitations ("pair lifts").

    psi(x) = exp(U(x)) D_up(y) D_down(y) [1 + sum over lifts c_class R_up(a -> A) R_down(b -> B)]

y are backflow coordinates.  In a lift an up electron goes from an occupied plane wave a to an empty one A and a down electron from b to B, with A + B = a + b;  R(a -> A) is the ratio
of the Slater determinant with wave a replaced by A to the original one.  Lifts related by symmetry share one coefficient: a class is the energy A^2 + B^2 - a^2 - b^2, the four shells,
the momentum transfer |A - a|^2, and whether a + b = 0.  Energies of lifts are in (2 pi / L)^2.

U = pairs (periodic Gaussians and a cusp) + density and spin shells + a capped three-electron field.

Entry point: build(instance) -> apply_fn(params, x) -> (sign, log|psi|), x of shape (batch, 3 N) in bohr.  JAX, double precision.  SPDX-License-Identifier: Apache-2.0"""
import itertools

import jax
import jax.numpy as jnp
import numpy as np

jax.config.update("jax_enable_x64", True)
PAIR_WIDTHS = np.array([0.34, 0.48, 0.68, 0.95, 1.35, 1.9, 2.7])  # units of rs
FIELD_WIDTHS = np.array([0.48, 0.68, 0.95, 1.35])


def norm2(w):
    return int((np.asarray(w) ** 2).sum())


class Cell:
    def __init__(self, instance):
        p = instance["params"]
        n = p["N_up"]
        assert instance["model"] == "HEG3D" and instance["lattice"] == "sc" and p["N_dn"] == n and p["twist"] == "Gamma"
        self.n, self.N, self.rs = n, 2 * n, float(p["rs"])
        self.L = (4 * np.pi * self.N / 3) ** (1 / 3)
        self.k = 2 * np.pi / self.L
        up = np.arange(self.N) < n
        self.same = (up[:, None] == up) * (1 - np.eye(self.N))
        self.anti = 1.0 * (up[:, None] != up)
        self.spin = np.where(up, 1.0, -1.0)
        self.cusp = self.rs * (self.same / 4 + self.anti / 2)
        w = np.array(sorted([q for q in itertools.product(range(-5, 6), repeat=3) if q > (0, 0, 0) and norm2(q) <= 20], key=lambda q: (norm2(q), q)))
        length = (w**2).sum(1)
        half = w[: (n - 1) // 2]  # one of each occupied pair +-q
        top = norm2(half[-1])
        assert (length <= top).sum() == len(half), "not a closed shell"
        shells = np.unique(length)[:4]
        self.shell = w[length <= shells[-1]]
        self.shell_of = np.searchsorted(shells, (self.shell**2).sum(1))
        self.occupied = np.array([[0, 0, 0]] + [s * q for q in half for s in (1, -1)])
        self.top = top

    def lifts(self, reach):
        """rows (a, A, b, B, class) for every lift of energy up to `reach`, and the empty waves they use"""
        w = np.array([q for q in itertools.product(range(-7, 8), repeat=3) if self.top < norm2(q) <= 2 * self.top + reach])
        w = w[np.lexsort((*w.T, (w**2).sum(1)))]
        index = {tuple(q): i for i, q in enumerate(w)}
        rows, keys = [], []
        for (a, p), (b, q) in itertools.product(enumerate(self.occupied), repeat=2):
            for A, x in enumerate(w):
                B = index.get(tuple(p + q - x))
                if B is None or norm2(x) + norm2(w[B]) - norm2(p) - norm2(q) > reach:
                    continue
                one, two = (norm2(p), norm2(x)), (norm2(q), norm2(w[B]))
                rows.append((a, A, b, B))
                keys.append((norm2(x) + norm2(w[B]) - norm2(p) - norm2(q), *min((one, two), (two, one)), norm2(x - p), int(not (p + q).any())))
        number = {q: i for i, q in enumerate(sorted(set(keys)))}
        rows = np.array(rows)
        used = np.unique(rows[:, [1, 3]])
        A, B = np.searchsorted(used, rows[:, 1]), np.searchsorted(used, rows[:, 3])
        return np.c_[rows[:, 0], A, rows[:, 2], B, [number[q] for q in keys]], w[used]


def cap(a, c):
    return a * (1 + (a / c) ** 6) ** (-1 / 6)


def make_field(C):
    """field(P, x) -> (pair part of U, backflow positions y, three-electron sums A, their two-electron part), x of shape (N, 3) in units of rs.

    Everything here is a sum over pairs of a function of the separation, so the derivative rule needs three derivatives per pair instead of the 3 N of automatic
    differentiation.  It gives the exact gradient and the exact sum of the second derivatives (Laplacian), which is all that a kinetic energy uses; single second derivatives and
    derivatives with respect to the parameters are not followed.  (The device is that of qmbl-heg3d-pair-amplitude/state.py.)  check.py compares it with plain differentiation."""
    N, k = C.N, C.k
    I, J = np.triu_indices(N, 1)
    channel = (C.anti[I, J] > 0) * 1
    cusp = C.cusp[I, J]
    r3 = np.sqrt(3.0)

    def pair(P, c, cusp, d):
        """37 numbers of one pair: even ones first (U, two-electron part of the three-electron field, 4 x 5 quadrupoles), then odd ones (backflow, 4 x 3 vectors)"""
        sn, v = jnp.sin(k * d), 1 - jnp.cos(k * d)
        s = sn * (1 + v / 3 + 2 * v * v / 15) / k  # periodic separation vector, d near contact
        tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum() / k**2  # r^2 / 2 near contact
        g, f = jnp.exp(-tau / PAIR_WIDTHS**2), jnp.exp(-tau / FIELD_WIDTHS**2)
        R = jnp.sqrt(2 * tau)
        X, Y, Z = s
        r2 = s @ s
        quadrupole = jnp.stack([r3 * X * Y, r3 * Y * Z, r3 * X * Z, r3 / 2 * (X * X - Y * Y), Z * Z - (X * X + Y * Y) / 2])
        u = g @ P["u"][:, c] + cusp * R * jnp.exp(-R * R)
        two = 2 * (f * f) @ (r2 * P["fv"][:, c] + r2 * r2 * P["ft"][:, c])
        move = (g @ P["h"][:, c]) * s + k * (P["flow"][0] * jnp.where(c == 0, 1.0, -1.0) + P["flow"][1]) * sn
        return jnp.concatenate([jnp.stack([u, two]), jnp.outer(f, quadrupole).ravel(), move, jnp.outer(f, s).ravel()])

    # which pairs belong to an electron and a channel; matrix products are much faster than scattered sums on a CPU
    first, last = np.zeros((2 * N, len(I))), np.zeros((2 * N, len(I)))
    first[2 * I + channel, np.arange(len(I))] = 1
    last[2 * J + channel, np.arange(len(I))] = 1
    even, odd = first + last, first - last
    apart = (odd[::2] + odd[1::2]).T  # positions to separations

    def gather(z):
        """sums over the partners of each electron, by channel: (N, 2, 37)"""
        return jnp.concatenate([even @ z[:, :22], odd @ z[:, 22:]], 1).reshape(N, 2, 37)

    def split(t, x):
        return t[:, :, 0].sum() / 2, x + t[:, :, 22:25].sum(1), t[:, :, 25:].reshape(N, 2, 4, 3), t[:, :, 2:22].reshape(N, 2, 4, 5), t[:, :, 1].sum() / 2

    pairs = jax.vmap(pair, (None, 0, 0, 0))

    @jax.custom_jvp
    def field(P, x):
        return split(gather(pairs(P, channel, cusp, apart @ x)), x)

    @field.defjvp
    def rule(primals, tangents):
        (P, x), dx = primals, tangents[1]
        P0, x0 = jax.lax.stop_gradient((P, x))
        second = ((x - x0) * dx).sum() / (3 * N)  # zero, with a slope that puts the Laplacian into the second derivatives
        d = apart @ x0
        one = jax.vmap(jax.jacfwd(pair, 3), (None, 0, 0, 0))(P0, channel, cusp, d)
        curve = jax.vmap(lambda c, q, d: sum(jax.jvp(lambda z: jax.jvp(lambda t: pair(P0, c, q, t), (z,), (e,))[1], (d,), (e,))[1] for e in jnp.eye(3)))(channel, cusp, d)
        t = gather(jnp.einsum("pma,pa->pm", one, apart @ dx)) + second * gather(2 * curve)
        return field(P, x), split(t, dx)

    return field


@jax.custom_jvp
def inverse(F):
    """Gauss-Jordan elimination with row pivoting; jnp.linalg.inv takes 30 ms in a batch on our CPU at 27 x 27, this takes well under 1 ms"""
    n = len(F)

    def step(c, M):
        column = jnp.where(jnp.arange(n) >= c, jnp.abs(M[:, c]), -1.0)
        p = jnp.argmax(column)
        top = M[p] / M[p, c]
        M = M.at[p].set(M[c])
        M = M - M[:, c][:, None] * top
        return M.at[c].set(top)

    M = jax.lax.fori_loop(0, n, step, jnp.concatenate([F, jnp.eye(n, dtype=F.dtype)], 1))
    return M[:, n:]


@inverse.defjvp
def inverse_rule(primals, tangents):
    G = inverse(*primals)
    return G, -G @ tangents[0] @ G


@jax.custom_jvp
def determinant(F):
    """sign (phase) and log|det F|; only the logarithm is differentiated, with `inverse`, because the rule of jnp.linalg.slogdet solves a linear system"""
    return tuple(jnp.linalg.slogdet(F))


@determinant.defjvp
def determinant_rule(primals, tangents):
    sign, value = determinant(*primals)
    return (sign, value), (jnp.zeros_like(sign), (inverse(*primals) * tangents[0].T).sum().real)


def log_psi(C, field, table, empty, P, x):
    """sign and log|psi| of one configuration, x of shape (N, 3) in units of rs"""
    n, N, k = C.n, C.N, C.k
    mine = {key: P[key] + 0 * x[0, 0] for key in ("u", "h", "flow", "fv", "ft")}  # the verifier's forward Laplacian wants every argument to depend on x
    U, y, vectors, quadrupoles, two = field(mine, x)

    phase = k * x @ C.shell.T
    for weight, coefficient in ((np.ones(N), P["p"]), (C.spin, P["ps"])):
        U += ((weight @ jnp.cos(phase)) ** 2 + (weight @ jnp.sin(phase)) ** 2 - N) @ coefficient[C.shell_of]

    # three-electron field: squares of each electron's summed vectors and quadrupoles, without the two-electron part
    three = -two
    for A, c in ((vectors, P["fv"]), (quadrupoles, P["ft"])):
        three += (c[:, 0] * (A[:, 0] ** 2).sum((0, 2)) + c[:, 1] * (A[:, 1] ** 2).sum((0, 2)) + 2 * c[:, 2] * (A[:, 0] * A[:, 1]).sum((0, 2))).sum()
    U += cap(three, 1.5 * N / 14)

    sign, value, ratio = 1.0, U, []
    for z in (y[:n], y[n:]):
        F = jnp.exp(1j * k * z @ C.occupied.T)
        phase_, log_ = determinant(F)
        ratio.append(inverse(F) @ jnp.exp(1j * k * z @ empty.T))
        sign, value = sign * phase_, value + log_
    a, A, b, B, q = table.T
    S = 1 + ((ratio[0][a, A] * ratio[1][b, B]).real * P["lift"][q]).sum()
    # the determinants of a closed shell are real up to a constant phase, i^((n-1)/2) for each spin: both together give (-1)^((n-1)/2)
    return jnp.sign(sign.real) * jnp.sign(S), value + jnp.log(jnp.abs(S))


def build(instance, rule=True):  # rule=False: plain automatic differentiation, for tests
    C = Cell(instance)
    field = make_field(C) if rule else make_field(C).fun
    tables = {}

    def apply_fn(params, x):
        count = params["lift"].shape[0]
        if count not in tables:  # the number of classes tells how far the lifts reach
            for reach in range(2, 13, 2):
                table, empty = C.lifts(reach)
                if table[:, 4].max() + 1 == count:
                    tables[count] = table, empty
                    break
            else:
                raise ValueError(f"no set of lifts has {count} classes")
        table, empty = tables[count]
        P = {key: jnp.asarray(value) for key, value in params.items()}
        return jax.vmap(lambda z: log_psi(C, field, table, empty, P, z.reshape(C.N, 3) / C.rs))(x)

    return apply_fn
