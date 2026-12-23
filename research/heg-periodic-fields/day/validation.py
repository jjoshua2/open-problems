"""2D wavefunction tests including independent orbital and Ewald evaluations."""

import sys
from itertools import product
from scipy.special import erfc
from joint2 import trial, envelope
from plane import bank, data, np, out


def grid(b):
    return np.array(list(product(range(-b, b + 1), repeat=2)))


def ewald(s, x):
    # Sum both signs in reciprocal space and include all self images in real space.
    n = s.n
    vol = np.linalg.det(s.L)
    a = 3.45 / np.sqrt(vol)
    delta = x[:, None] - x[None, :]
    frac = delta @ np.linalg.inv(s.L)
    dx = (frac - np.rint(frac)) @ s.L
    E = -n * a / np.sqrt(np.pi) - n * n * np.sqrt(np.pi) / (vol * a)
    for shift in grid(4) @ s.L:
        r = np.linalg.norm(dx + shift, axis=-1)
        r = r[r > 0]
        E += 0.5 * np.sum(erfc(a * r) / r)
    q = grid(16) @ (2 * np.pi * np.linalg.inv(s.L.T))
    r = np.linalg.norm(q, axis=1)
    rho = np.exp(1j * x @ q.T).sum(0)
    E += np.pi / vol * np.sum((abs(rho) ** 2 * erfc(r / (2 * a)))[r > 0] / r[r > 0])
    return 1.0e6 * E / (n * s.rs)


def nearest(s, v):
    c = v @ np.linalg.inv(s.L)
    z = np.rint(c).astype(int)
    d = (c - z)[..., None, :] - grid(1)
    a = d @ s.L
    i = np.argmin((a * a).sum(-1), axis=-1)
    return v - (z + grid(1)[i]) @ s.L, z + grid(1)[i]


def orbital(s, x):
    p = s.p
    v, _ = nearest(s, x[:, None] - x[None, :])
    t = (v * v).sum(2)
    d = np.sqrt(t)
    q = np.minimum(t / 36.0, 1.0)
    g = (1 - q**4) ** 3 * (
        (p[95] + p[96] * t) * np.exp(-t)
        + p[97] * 3.5**2 / (1 + 2.5 * np.sqrt(t + 0.09)) ** 2 / np.sqrt(t + 0.09)
    )
    np.testing.assert_array_equal(p[73:81], p[81:89])
    g += np.minimum(d - p[100], 0) ** 3 * np.polynomial.polynomial.polyval(d, p[73:81])
    u = x + (v * g[:, :, None]).sum(1)
    v, j = nearest(s, u[:, None] - s.site[None, :])
    t = (v * v).sum(2)
    w = np.clip((1 - t / (9.4**2 if s.n == 128 else s.L[0, 0] ** 2 / 4)) / 0.36, 0, 1)
    f = (
        np.exp(-0.5 * p[0] * t)
        * w**3
        * (10 - 15 * w + 6 * w * w)
        * (-1.0) ** (j @ np.array([1, s.tw]))
    )
    if not s.pure:
        return np.linalg.slogdet(f)
    # Actual Euler-rotated spin orbitals, two spare quadrature points.
    nodes, weights = np.polynomial.legendre.leggauss(s.order + 2)
    t = (nodes + 1) / 2
    c, b = np.sqrt(1 - t), np.sqrt(t)
    m = s.m
    rot = np.stack([c, -b, b, c], 1).reshape(-1, 2, 2)
    mat = f[None, :, :] * rot.repeat(m, 1).repeat(m, 2)
    u, v = np.linalg.slogdet(mat)
    r = (u * weights) @ np.exp(v - v.max()) / 2
    return np.sign(r), v.max() + np.log(abs(r))


def raising(s, x):
    m = s.m
    # Final m+1 up. Each antecedent moves one of those to the first down slot.
    perms = [np.r_[0:i, i + 1 : m + 1, i, m + 1 : s.n] for i in range(m + 1)]
    vals = s.ev(x[np.array(perms)], 1)
    z = (
        vals[:, 1]
        * (-1.0) ** np.arange(m, -1, -1)
        * np.exp(vals[:, 0] - vals[:, 0].max())
    )
    return abs(z.sum()) / np.linalg.norm(z, 1)


def move(s, x, base):
    # Exchange two nearby equal-spin rows along a semicircle, keeping them separated.
    i, j = 0, 1
    u = x[i] - x[j]
    v = np.array([-u[1], u[0]])

    def sample(t):
        y = x.copy()
        w = (np.cos(np.pi * t) * u + np.sin(np.pi * t) * v) / 2
        y[i] = (x[i] + x[j]) / 2 + w
        y[j] = (x[i] + x[j]) / 2 - w
        return y

    a, b = 0.0, 1.0
    sign = base.ev(x)[0, 1]
    assert base.ev(sample(1))[0, 1] == -sign
    for _ in range(34):
        t = (a + b) / 2
        if base.ev(sample(t))[0, 1] == sign:
            a = t
        else:
            b = t
    y = sample((a + b) / 2)
    r = np.linalg.norm(nearest(s, y[:, None] - y[None, :])[0], axis=2)
    test = [y, sample(a - 0.0001), sample(b + 0.0001)]
    out = {}
    for tag, state in [("parent", base), ("trial", s)]:
        z = state.ev(np.array(test), 1)
        out[tag] = z[:, 1] * np.exp(z[:, 0] - z[1:, 0].max())
    out["minSep"] = r[np.triu_indices(s.n, 1)].min()
    return out


def verify(key):
    d = data(key)
    assert d["valid"]
    s = trial(d, d["fit"])
    x = bank("day/" + key)[0][0, -1]
    a = envelope(d, d["fit"])
    vals = s.ev(x, 2)[0]
    sign, log = orbital(s, x)
    err = abs(log + a.ev(x)[0, 0] - vals[0])
    assert sign == vals[1] and err < 1e-7, (err, sign, vals[1])
    pot = abs(ewald(s, x) - vals[4])
    assert pot < 1e-5, pot
    spin = raising(s, x) if s.pure else None
    assert spin is None or spin < 1.0e-8, spin
    trans = []
    for k in range(2):
        y = x.copy()
        y[0] += s.L[k]
        u, v = s.ev(np.stack([y, x + s.unit[k]]), 1)
        assert u[1] == vals[1] * (-1 if k == 0 or s.tw else 1)
        assert v[1] == vals[1]
        trans.extend([abs(u[0] - vals[0]), abs(v[0] - vals[0])])
    assert max(trans) < 1e-7

    def trace(h):
        I = np.eye(x.size).reshape(-1, s.n, 2)
        plus = s.ev(x + h * I)
        minus = s.ev(x - h * I)
        assert (plus[:, 1] == minus[:, 1]).all()
        return (plus[:, 5:] - minus[:, 5:]).trace() / (2 * h)

    lap = (4 * trace(0.00002) - trace(0.00004)) / 3
    fd = abs(lap - vals[2]) * s.K
    assert fd < 1.0e-3, fd
    result = dict(
        orbitalLog=err,
        sign=sign,
        potential=pot,
        raising=spin,
        wrapAndCell=max(trans),
        kineticFD=fd,
    )
    if d["fit"] and "params" in data(d["fit"]):
        result["node"] = move(s, x, trial(d, None))
    print(key, result, flush=True)
    out("test_" + key, result)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        verify(key)
