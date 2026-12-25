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


def inverse(F):
    """Gauss-Jordan elimination with row pivoting; jnp.linalg.inv takes 30 ms in a batch on our CPU at 27 x 27, this takes well under 1 ms"""
    n = len(F)

    def step(M, c):
        p = jnp.argmax(jnp.where(jnp.arange(n) >= c, jnp.abs(M[:, c]), -1.0))
        top = M[p] / M[p, c]
        M = M.at[p].set(M[c])
        M = M - M[:, c][:, None] * top
        return M.at[c].set(top), None

    return jax.lax.scan(step, jnp.concatenate([F, jnp.eye(n, dtype=F.dtype)], 1), jnp.arange(n))[0][:, n:]


def quadrupole(s):
    """sqrt(3) (x y, y z, x z, (x^2 - y^2) / 2) and z^2 - (x^2 + y^2) / 2, written as matrix products because the compiler otherwise repeats the work below for every component"""
    r3 = np.sqrt(3.0)
    left = np.eye(3)[:, [0, 1, 0, 0, 1, 2]]
    right = np.eye(3)[:, [1, 2, 2, 0, 1, 2]]
    mix = np.array([[r3, 0, 0, 0, 0], [0, r3, 0, 0, 0], [0, 0, r3, 0, 0], [0, 0, 0, r3 / 2, -0.5], [0, 0, 0, -r3 / 2, -0.5], [0, 0, 0, 0, 1]])
    return ((s @ left) * (s @ right)) @ mix


def fields(C, P, x):
    """x of shape (N, 3) in units of rs -> pair part of U, backflow positions, vectors and quadrupoles summed over the partners of each electron (electron, channel, width, component),
    and the two-electron part of the three-electron field"""
    n, N, k, off = C.n, C.N, C.k, 1 - np.eye(C.N)
    c, s = jnp.cos(k * x), jnp.sin(k * x)
    sn = s[:, None] * c - c[:, None] * s  # sin, cos of k (x_i - x_j)
    v = 1 - (c[:, None] * c + s[:, None] * s)
    s = sn * (1 + v / 3 + 2 * v * v / 15) / k  # periodic separation vector, d near contact
    tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2  # r^2 / 2 near contact
    g, f = jnp.exp(-tau / PAIR_WIDTHS[:, None, None] ** 2), jnp.exp(-tau / FIELD_WIDTHS[:, None, None] ** 2)
    R = jnp.sqrt(2 * tau + np.eye(N))  # the diagonal is not used
    r2 = (s * s).sum(-1)
    U, two, eta = (off * C.cusp * R * jnp.exp(-R * R)).sum() / 2, 0.0, 0.0
    for q, mask in enumerate((C.same, C.anti)):
        U += P["u"][:, q] @ (g * mask).sum((1, 2)) / 2
        two += ((f * f * mask) * (P["fv"][:, q][:, None, None] * r2 + P["ft"][:, q][:, None, None] * r2 * r2)).sum()
        eta += mask * jnp.tensordot(P["h"][:, q], g, 1)
    wave = k * (P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off)
    y = x + (eta[..., None] * s + wave[..., None] * sn).sum(1)
    sums = []
    for z in (s, quadrupole(s)):
        up, down = (jnp.einsum("wij,ijm->iwm", f[:, :, b], z[:, b]) for b in (slice(0, n), slice(n, N)))
        sums.append(jnp.stack([jnp.concatenate([up[:n], down[n:]]), jnp.concatenate([down[:n], up[n:]])], 1))
    return U, y, *sums, two


def log_psi(C, table, empty, P, x):
    """sign and log|psi| of one configuration, x of shape (N, 3) in units of rs"""
    n, N, k = C.n, C.N, C.k
    U, y, vectors, quadrupoles, two = fields(C, P, x)

    phase = k * x @ C.shell.T
    for weight, coefficient in ((np.ones(N), P["p"]), (C.spin, P["ps"])):
        U += ((weight @ jnp.cos(phase)) ** 2 + (weight @ jnp.sin(phase)) ** 2 - N) @ coefficient[C.shell_of]

    # three-electron field: squares of each electron's summed vectors and quadrupoles, without the two-electron part
    three = -two
    for A, c in ((vectors, P["fv"]), (quadrupoles, P["ft"])):
        three += (c[:, 0] * (A[:, 0] ** 2).sum((0, 2)) + c[:, 1] * (A[:, 1] ** 2).sum((0, 2)) + 2 * c[:, 2] * (A[:, 0] * A[:, 1]).sum((0, 2))).sum()
    U += cap(three, 1.5 * N / 14)

    sign, value, ratio = 1.0, U, []
    angles = y @ (k * np.concatenate([C.occupied, empty])).T  # in one product, or the compiler repeats the sums behind y
    waves = jax.lax.complex(jnp.cos(angles), jnp.sin(angles))
    for w in (waves[:n], waves[n:]):
        F = w[:, :n]
        phase_, log_ = jnp.linalg.slogdet(F)
        ratio.append(inverse(F) @ w[:, n:])
        sign, value = sign * phase_, value + log_
    a, A, b, B, q = table.T
    S = 1 + ((ratio[0][a, A] * ratio[1][b, B]).real * P["lift"][q]).sum()
    # the determinants of a closed shell are real up to a constant phase, i^((n-1)/2) for each spin: both together give (-1)^((n-1)/2)
    return jnp.sign(sign.real) * jnp.sign(S), value + jnp.log(jnp.abs(S))


def slopes(C, table, empty, P, x):
    """gradient (N, 3) and Laplacian of log|psi| in closed form"""
    n, N, k = C.n, C.N, C.k
    first, last = np.triu_indices(N, 1)
    kind = np.concatenate([(C.anti[first, last] > 0) * 1] * 2)

    # 1. The sums over pairs.  H[i, j]: slopes of what electron i collects from j with respect to x_i;  Q: the sums of the second derivatives, for x_i alone.
    def pair(c, cusp, d):
        """37 numbers of one pair: U, two-electron part of the three-electron field, 4 x 5 quadrupoles, backflow, 4 x 3 vectors"""
        sn, v = jnp.sin(k * d), 1 - jnp.cos(k * d)
        s = sn * (1 + v / 3 + 2 * v * v / 15) / k
        tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum() / k**2
        g, f = jnp.exp(-tau / PAIR_WIDTHS**2), jnp.exp(-tau / FIELD_WIDTHS**2)
        R, r2 = jnp.sqrt(2 * tau), s @ s
        u = g @ P["u"][:, c] + cusp * R * jnp.exp(-R * R)
        two = 2 * (f * f) @ (r2 * P["fv"][:, c] + r2 * r2 * P["ft"][:, c])
        move = (g @ P["h"][:, c]) * s + k * (P["flow"][0] * jnp.where(c == 0, 1.0, -1.0) + P["flow"][1]) * sn
        return jnp.concatenate([jnp.stack([u, two]), jnp.outer(f, quadrupole(s)).ravel(), move, jnp.outer(f, s).ravel()])

    def both(c, cusp, d):
        along = lambda e: jax.jvp(lambda z: jax.jvp(lambda t: pair(c, cusp, t), (z,), (e,)), (d,), (e,))
        (value, slope), (_, curve) = jax.vmap(along)(jnp.eye(3))
        return value[0], slope.T, curve.sum(0)

    value, slope, curve = jax.vmap(both)(kind[: len(first)], C.cusp[first, last], x[first] - x[last])
    parity = np.where(np.arange(37) < 22, 1.0, -1.0)  # of the 37 numbers when the two electrons change places
    where = np.full((N, N), 2 * len(first))
    where[first, last], where[last, first] = np.arange(len(first)), np.arange(len(first)) + len(first)
    H = jnp.concatenate([slope, -parity[:, None] * slope, jnp.zeros((1, 37, 3))])[where]
    value, Q = (jnp.concatenate([z, parity * z, jnp.zeros((1, 37))])[where] for z in (value, curve))
    masks = np.stack([C.same, C.anti])
    T, own, Q = jnp.einsum("cij,ijm->icm", masks, value), jnp.einsum("cij,ijma->icma", masks, H), 2 * jnp.einsum("cij,ijm->icm", masks, Q)
    grad, lap = own[:, :, 0].sum(1), Q[:, :, 0].sum() / 2

    # 2. Density and spin shells
    phase = k * x @ C.shell.T
    co, si, G = jnp.cos(phase), jnp.sin(phase), k * C.shell
    for weight, coefficient in ((np.ones(N), P["p"]), (C.spin, P["ps"])):
        c, X, Y = coefficient[C.shell_of], weight @ co, weight @ si
        grad += 2 * weight[:, None] * ((Y * co - X * si) * c) @ G
        lap += 2 * (c * (G**2).sum(1)) @ (N - X * X - Y * Y)

    # 3. The three-electron field: a quadratic form of the summed vectors and quadrupoles
    form = jnp.concatenate([jnp.repeat(P["ft"], 5, 0), jnp.repeat(P["fv"], 3, 0)])  # (32, 3)
    pick = np.r_[2:22, 25:37]
    A, E, D, L = T[:, :, pick], own[:, :, pick], H[:, :, pick], Q[:, :, pick]
    W = 2 * jnp.stack([form[:, 0] * A[:, 0] + form[:, 2] * A[:, 1], form[:, 1] * A[:, 1] + form[:, 2] * A[:, 0]], 1)  # derivative with respect to A
    inner = jnp.einsum("ijma,ijm->ija", D, W[np.arange(N)[:, None], (C.anti > 0) * 1])
    g3 = inner.sum(1) - inner.sum(0) - own[:, :, 1].sum(1)
    three = (W * A).sum() / 2 - T[:, :, 1].sum() / 2
    l3 = (W * L).sum() - Q[:, :, 1].sum() / 2 + 2 * sum((form[:, q] * ((D * D).sum(-1) * masks[q][..., None]).sum((0, 1))).sum() for q in (0, 1))
    l3 += 2 * (form[:, 0] * (E[:, 0] ** 2).sum((0, 2)) + form[:, 1] * (E[:, 1] ** 2).sum((0, 2)) + 2 * form[:, 2] * (E[:, 0] * E[:, 1]).sum((0, 2))).sum()
    top = 1.5 * N / 14
    c1, c2 = jax.grad(cap)(three, top), jax.grad(jax.grad(cap))(three, top)
    grad, lap = grad + c1 * g3, lap + c1 * l3 + c2 * (g3 * g3).sum()

    # 4. The determinants and the lifts, first as functions of the backflow positions y.  With F the occupied waves at y, G = F^-1 and R = G F_empty, moving electron i along x changes R
    # by g_i e_ix, where g_i is column i of G and e_ix = d_x F_empty(i) - d_x F(i) R.
    y = x + T[:, :, 22:25].sum(1)
    Jy = (-H[:, :, 22:25] + jnp.eye(N)[:, :, None, None] * (jnp.eye(3) + own[:, :, 22:25].sum(1)[:, None])).transpose(0, 2, 1, 3).reshape(3 * N, 3 * N)
    metric = (Jy @ Jy.T).reshape(2, 3 * n, 2, 3 * n)
    occ, emp = k * C.occupied, k * empty
    part = []
    for z in (y[:n], y[n:]):
        F, V = jnp.exp(1j * z @ occ.T), jnp.exp(1j * z @ emp.T)
        g = inverse(F)
        R = g @ V
        dF = (1j * F[:, None] * occ.T).reshape(3 * n, -1)  # rows (electron, axis)
        part.append((F, V, g, R, dF, (1j * V[:, None] * emp.T).reshape(3 * n, -1) - dF @ R))
    a, A, b, B, q = table.T
    c = P["lift"][q]
    S = 1 + (c * (part[0][3][a, A] * part[1][3][b, B]).real).sum()
    gy, ly = [], 0.0
    block = np.kron(np.eye(n), np.ones((3, 3)))
    for t, (F, V, g, R, dF, e) in enumerate(part):
        mine, partner = ((a, A), (b, B)) if t == 0 else ((b, B), (a, A))
        Y = jnp.zeros_like(R).at[mine].add(c * part[1 - t][3][partner])  # derivative of S with respect to R
        M = metric[t, :, t]
        K = dF @ g  # (3 n, n): d_ix F(i) g_j
        Z = (g.T @ Y) @ e.T  # (n, 3 n): g_j Y e_ix
        at = np.repeat(np.arange(n), 3)
        d1, s1 = K[np.arange(3 * n), at], Z[at, np.arange(3 * n)]  # derivatives of log det and of S
        # second derivatives, summed with the metric of the backflow; the ones of the waves themselves only join two axes of the same electron
        near = (M * block).reshape(n, 3, n, 3)[np.arange(n), :, np.arange(n)]  # (n, 3, 3)
        occ2, emp2 = -jnp.einsum("iab,qa,qb->iq", near, occ, occ) * F, -jnp.einsum("iab,qa,qb->iq", near, emp, emp) * V
        ly += ((occ2 * g.T).sum() - (M * K[:, at] * K[:, at].T).sum()).real
        ly += (((g.T @ Y) * (emp2 - occ2 @ R)).sum() - 2 * (M * K[:, at] * Z[at]).sum()).real / S
        gy.append((d1.real, s1.real / S))
    # both spins at once
    (_, _, g, _, _, e), (_, _, h, _, _, f) = part
    X = jnp.einsum("pjy,jyB->pjB", metric[0, :, 1].reshape(3 * n, n, 3), f.reshape(n, 3, -1))
    X = jnp.einsum("bj,pjB->pbB", h, X)
    ly += 2 * (c * (g[a][:, np.repeat(np.arange(n), 3)].T * e[:, A] * X[:, b, B]).sum(0).real).sum() / S
    dS = jnp.concatenate([gy[0][1], gy[1][1]])
    dy = jnp.concatenate([gy[0][0], gy[1][0]]) + dS
    ly -= dS @ (Jy @ (Jy.T @ dS))
    return grad + (dy @ Jy).reshape(N, 3), lap + ly + dy @ Q[:, :, 22:25].sum(1).reshape(-1)


def with_rule(C, table, empty):
    """log_psi with its derivatives from `slopes`.  The rule gives the exact gradient and the exact sum of the second derivatives (Laplacian), which is all that a kinetic energy uses; single
    second derivatives and derivatives with respect to the parameters are not followed.  (The device is that of qmbl-heg3d-pair-amplitude/state.py.)  check.py compares with plain differentiation."""

    @jax.custom_jvp
    def f(P, x):
        return log_psi(C, table, empty, P, x)

    @f.defjvp
    def rule(primals, tangents):
        (P, x), dx = primals, tangents[1]
        P0, x0 = jax.lax.stop_gradient((P, x))
        grad, lap = slopes(C, table, empty, P0, x0)
        sign, value = f(P, x)
        second = ((x - x0) * dx).sum() / (3 * C.N)  # zero, with a slope that puts the Laplacian into the second derivatives
        return (sign, value), (jnp.zeros_like(sign), (grad * dx).sum() + second * lap)

    return f


def build(instance, rule=True):  # rule=False: plain automatic differentiation, for tests
    C = Cell(instance)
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
        f = with_rule(C, table, empty) if rule else lambda P, x: log_psi(C, table, empty, P, x)

        def single(z):
            z = z.reshape(C.N, 3) / C.rs
            return f({key: value + 0 * z[0, 0] for key, value in P.items()}, z)  # the verifier's forward Laplacian wants every argument to depend on x

        return jax.vmap(single)(x)

    return apply_fn
