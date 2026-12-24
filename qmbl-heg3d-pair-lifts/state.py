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


def log_psi(C, table, empty, P, x):
    """sign and log|psi| of one configuration, x of shape (N, 3) in units of rs"""
    n, N, k, off = C.n, C.N, C.k, 1 - np.eye(C.N)
    d = x[:, None] - x[None]
    sn, v = jnp.sin(k * d), 1 - jnp.cos(k * d)
    s = sn * (1 + v / 3 + 2 * v * v / 15) / k  # periodic separation vector, d near contact
    tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2  # r^2 / 2 near contact
    channel = np.stack([C.same, C.anti], -1)
    g = jnp.exp(-tau[..., None] / PAIR_WIDTHS**2)

    R = jnp.sqrt(2 * tau + np.eye(N))  # the diagonal is not used
    U = 0.5 * (off * (jnp.einsum("wc,ijc,ijw->ij", P["u"], channel, g) + C.cusp * R * jnp.exp(-R * R))).sum()

    phase = k * x @ C.shell.T
    for weight, coefficient in ((np.ones(N), P["p"]), (C.spin, P["ps"])):
        U += ((weight @ jnp.cos(phase)) ** 2 + (weight @ jnp.sin(phase)) ** 2 - N) @ coefficient[C.shell_of]

    # three-electron field: squares of each electron's summed vectors and quadrupoles, without the two-electron part
    f = jnp.exp(-tau[..., None] / FIELD_WIDTHS**2)
    r2 = (s * s).sum(-1)
    X, Y, Z = s[..., 0], s[..., 1], s[..., 2]
    r3 = np.sqrt(3.0)
    quadrupole = jnp.stack([r3 * X * Y, r3 * Y * Z, r3 * X * Z, r3 / 2 * (X * X - Y * Y), Z * Z - (X * X + Y * Y) / 2], -1)
    field = 0.0
    for basis, c, power in ((s, P["fv"], r2), (quadrupole, P["ft"], r2 * r2)):
        A = jnp.einsum("ijw,ijc,ijm->wicm", f, channel, basis)
        field += (jnp.einsum("w,wim->", c[:, 0], A[:, :, 0] ** 2) + jnp.einsum("w,wim->", c[:, 1], A[:, :, 1] ** 2) + 2 * jnp.einsum("w,wim->", c[:, 2], A[:, :, 0] * A[:, :, 1]))
        field -= jnp.einsum("ijw,ijc,ij,wc->", f * f, channel, power, c[:, :2])
    U += cap(field, 1.5 * N / 14)

    eta = off * jnp.einsum("wc,ijc,ijw->ij", P["h"], channel, g)
    wave = k * (P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off)
    y = x + (eta[..., None] * s + wave[..., None] * sn).sum(1)

    sign, value, ratio = 1.0, U, []
    for z in (y[:n], y[n:]):
        F = jnp.exp(1j * k * z @ C.occupied.T)
        phase_, log_ = jnp.linalg.slogdet(F)
        ratio.append(jnp.linalg.inv(F) @ jnp.exp(1j * k * z @ empty.T))  # much faster on CPU than solve in a batch
        sign, value = sign * phase_, value + log_
    a, A, b, B, q = table.T
    S = 1 + ((ratio[0][a, A] * ratio[1][b, B]).real * P["lift"][q]).sum()
    # the determinants of a closed shell are real up to a constant phase, i^((n-1)/2) for each spin: both together give (-1)^((n-1)/2)
    return jnp.sign(sign.real) * jnp.sign(S), value + jnp.log(jnp.abs(S))


def build(instance):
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
        return jax.vmap(lambda z: log_psi(C, table, empty, P, z.reshape(C.N, 3) / C.rs))(x)

    return apply_fn
