"""Small exact spin-space projection and independent BCC/triangular checks."""

import itertools
import math

import numpy as np
from run import State, read, rule, save
from scipy.linalg import null_space
from scipy.optimize import brentq


def pencil(a, t):
    h = a.copy()
    m = len(a) // 2
    h[:m, m:] *= -t
    h[m:, m:] *= 1 - t
    return h


def direct(a):
    return math.fsum(
        w * np.linalg.det(pencil(a, t)) for t, w in rule((len(a) // 2 + 2) // 2)
    )


def relative(v, w):
    return np.linalg.norm(v - w) / np.linalg.norm(w)


def tiny():
    # Real localized Gaussian orbitals on a 2x4 stripe torus, common compact
    # backflow and scalar opposite-spin cusp. Compare all balanced components.
    n = 8
    m = 4
    site = np.array(list(itertools.product(range(2), range(4))), float) * 2
    L = np.array([4.0, 8.0])
    x = site + np.random.default_rng(41).normal(size=site.shape) * 0.63
    v = x[:, None] - x
    v -= L * np.rint(v / L)
    d = np.linalg.norm(v, axis=2)
    y = x + 0.24 * np.sum(v * np.maximum(1 - (d / 2) ** 2, 0)[:, :, None] ** 3, 1)
    u = y[:, None] - site
    u -= L * np.rint(u / L)
    A = np.exp(-0.52 * (u * u).sum(2))
    J = np.exp(-np.tril(32 * 1.3 / 6 * np.maximum(1 - d / 1.3, 0) ** 6, -1).sum())

    def basis(k):
        return list(map(frozenset, itertools.combinations(range(n), k)))

    b = basis(m)
    raiseop = np.array([[s < t for s in b] for t in basis(m + 1)], float)
    U = null_space(raiseop)
    assert U.shape == (70, 14)
    vals = []
    for s in b:
        order = sorted(s) + sorted(set(range(n)) - s)
        sign = (-1) ** sum(i > j for i, j in itertools.combinations(order, 2))
        a = A[order]
        vals.append([sign * J * np.linalg.det(pencil(a, 0)), sign * J * direct(a)])
    parent, pure = np.array(vals).T
    z = U @ (U.T @ parent)

    def swap(i, j):
        return np.eye(len(b))[
            [b.index(s ^ {i, j} if (i in s) != (j in s) else s) for s in b]
        ]

    P, Q = [(np.eye(len(b)) - swap(*ij)) / 2 for ij in [(0, 4), (4, 2)]]
    C = P @ Q - Q @ P
    # Sandwiching each edge generator with a short-range gate isolates an
    # approaching pair. Check the exact derivative of exp(H) on the full space.
    from scipy.linalg import expm

    def channels(t):
        H = 32 * t * (P + (np.eye(len(b)) - P) / 3) + 0.4 * (1 - np.exp(-t * t)) * Q
        return expm(H) @ pure

    h = 1.0e-6
    deriv = (channels(h) - channels(-h)) / (2 * h)

    def slope(R):
        return (R @ pure) @ (R @ deriv) / np.linalg.norm(R @ pure) ** 2

    return dict(
        error=relative(pure, z),
        raising=np.linalg.norm(raiseop @ pure) / np.linalg.norm(pure),
        displacement=np.linalg.norm(x - y),
        scalar=J,
        commutator=np.linalg.norm(C @ pure) / np.linalg.norm(pure),
        channelSlopes=[slope(P), slope(np.eye(70) - P)],
        operatorRaise=np.linalg.norm(raiseop @ channels(0.3))
        / np.linalg.norm(channels(0.3)),
    )


def localized(n):
    m = n // 2
    q = rule((m + 2) // 2)
    amps = np.array(
        [
            math.fsum(w * (-t) ** k * (1 - t) ** (m - k) for t, w in q)
            for k in range(m + 1)
        ]
    )
    masses = np.square(
        amps * np.array([float(math.comb(m, k)) for k in range(m + 1)]) * (m + 1)
    )
    return abs(masses - 1).max()


def global_check():
    s = State()
    rng = np.random.default_rng(371)
    x = np.repeat(s.site[None], 1024, axis=0)
    hs = np.zeros(28)
    worst = 0
    for _ in range(48):
        y, ratio = s.redraw(x, rng)
        k = s.colors(x)[1]
        l = s.colors(y)[1]
        worst = max(worst, abs(ratio - 2 * (s.logc[l] - s.logc[k])).max())
        hs += np.bincount(l, minlength=28)
        x = y
    return dict(
        hist=hs, chi2=((hs - hs.mean()) ** 2).sum() / hs.mean(), logRatioError=worst
    )


def bcc_orb(s, x, old=False):
    L = s.L[0, 0]
    y = x
    if not old:
        v = x[:, None] - x
        v -= L * np.rint(v / L)
        t = (v * v).sum(2)
        y = x + (
            v * ((s.p[95] + s.p[96] * t) * np.maximum(0, 1 - t / 9) ** 3)[:, :, None]
        ).sum(1)
    v = y[:, None] - s.site
    b = np.rint(v / L)
    v -= L * b
    t = np.sum(v * v, 2)
    z = np.clip((1 - 4 * t / L**2) / 0.36, 0, 1)
    a = read("winding/data/bcc54")["history"][-1]["p"][0] if old else s.p[0]
    return (
        np.exp(-0.5 * a * t)
        * z**3
        * (10 - 15 * z + 6 * z * z)
        * ((-1.0) ** b[:, :, 0] if old else 1.0)
    )


def crossing(s):
    x = s.site + np.random.default_rng(80).normal(size=s.site.shape) * 0.21

    # Exchange nearest A and B along a bent path avoiding all collisions.
    def path(t, j=27):
        y = x.copy()
        v = t * (x[j] - x[0]) + np.sin(np.pi * t) * np.array([0.36, -0.27, 0.07])
        y[0] += v
        y[j] -= v
        return y

    t = brentq(lambda t: np.linalg.det(bcc_orb(s, path(t), True)), 0, 1, xtol=1.0e-14)
    y = path(t)
    A = bcc_orb(s, y)
    v = y[:, None] - y
    v -= s.L[0, 0] * np.rint(v / s.L[0, 0])

    def old(t):
        return np.linalg.det(bcc_orb(s, path(t), True))

    z = y.copy()
    z[27] = z[0]
    w = y.copy()
    w[1] = w[0]
    # rank-two row exchange with fixed measured-spin rows
    ij = [0, 27]
    sw = A.copy()
    sw[ij] = A[ij[::-1]]
    vals = []
    for u, r in rule(14):
        B = pencil(A, u)
        V = pencil(sw, u)[ij] - B[ij]
        vals.append(
            r
            * np.linalg.det(B)
            * np.linalg.det(np.eye(2) + V @ np.linalg.solve(B, np.eye(54)[:, ij]))
        )

    # Locate a released-family zero and perturb the two nodal parameters.
    def f(a):
        return direct(bcc_orb(s, path(a, 9)))

    root = brentq(f, 0, 1, xtol=1.0e-14)
    shifts = []
    for i, step in [(0, 0.3), (95, 0.05)]:
        s.p[i] += step
        shifts.append(brentq(f, 0, 1) - root)
        s.p[i] -= step
    near = np.stack([path(root + u, 9) for u in [-1.0e-6, 1.0e-6]])
    q = s.ev(near, 1)

    # Same scalar outside pencil cancels in ratio to fixed-Sz state.
    def test(x):
        a = bcc_orb(s, x)
        u = State(kind="fixed")
        u.p[:] = s.p
        z, b = s.ev(x)[0], u.ev(x)[0]
        return (
            z[1] * b[1] * np.exp(z[0] - b[0]) * np.linalg.det(pencil(a, 0)) / direct(a)
        )

    return dict(
        t=t,
        separation=np.min(np.linalg.norm(v, axis=2) + 100 * np.eye(54)),
        old=[old(t + i) for i in [-0.001, 0, 0.001]],
        released=direct(A),
        opposite=direct(bcc_orb(s, z)),
        same=direct(bcc_orb(s, w)),
        rank2=abs(sum(vals) / direct(sw) - 1),
        native=test(y),
        nodeShift=shifts,
        near=[test(p) for p in near],
        nearSigns=q[:, 1],
        nearK=s.kinetic(q),
    )


def check(s):
    n = s.n
    m = n // 2
    d = s.d
    x = s.site + np.random.default_rng(n).normal(size=s.site.shape) * 0.27
    z = s.ev(x, 2)[0]
    assert z[1]
    cases = [x + u for u in s.cell]
    for u in s.L:
        y = x.copy()
        y[0] += u
        cases.append(y)
    y = x.copy()
    y[[0, 1]] = y[[1, 0]]
    cases.append(y)
    a = s.ev(cases)
    sign = a[:, 1] * z[1]
    expected = [1] * d + ([1] * 3 if d == 3 else [-1, (-1) ** int(s.p[101])]) + [-1]
    assert list(sign) == expected, (sign, expected)
    err = abs(a[:, 0] - z[0]).max()
    y = np.repeat(x[None], m + 1, 0)
    for i in range(m):
        y[i, [i, m]] = y[i, [m, i]]
    q = s.ev(y)
    v = q[:, 1] * np.exp(q[:, 0] - max(q[:, 0]))
    v[:-1] *= -1
    res = abs(v.sum()) / abs(v).sum()

    def fd(h):
        u = x.ravel()
        dx = h * np.eye(n * d)
        l, r = np.split(s.ev(np.r_[u + dx, u - dx]), 2)
        trace = np.trace(l[:, 5:] - r[:, 5:]) / (2 * h)

        def ratio(a):
            return a[:, 1] * z[1] * np.exp(a[:, 0] - z[0])

        return np.r_[
            trace,
            z[4] - s.K * np.sum(ratio(l) + ratio(r) - 2) / h**2,
            (l[:, 0] - r[:, 0]) / (2 * h),
        ]

    delta = abs(
        (4 * fd(0.00045) - fd(0.0009)) / 3
        - np.r_[z[2], z[4] + s.kinetic(z[None]), z[5:]]
    )
    mad = s.ev(s.site, 2)[0, 4] * s.rs / 1e6
    return dict(
        sign=sign,
        sym=err,
        raiseError=res,
        grad=delta[2:].max(),
        trace=delta[0],
        energy=delta[1],
        mad=mad,
    )


if __name__ == "__main__":
    s = State()
    s.p[:] = read("release/data/fitspin")["p"]
    out = dict(
        tiny=tiny(),
        localized=[localized(n) for n in (54, 64, 108, 128)],
        sampler=global_check(),
        cross=crossing(s),
    )
    print(out, flush=True)
    for name, u in [
        ("bcc", s),
        ("tri", State(64)),
        ("L10", State(128)),
        ("L11", State(128, tw=1)),
    ]:
        out[name] = check(u)
        print(name, out[name], flush=True)
    save("checks", out)


def cusp(s):
    # Relative singlet/triplet from spatial even/odd parts for opposite spins.
    # Extrapolate the triplet log derivative after dividing out its linear zero.
    x = s.site + np.random.default_rng(646).normal(size=s.site.shape) * 0.18
    i, j = 0, s.m
    mid = 0.5 * (x[i] + x[j])
    axis = x[i] - x[j]
    axis /= np.linalg.norm(axis)
    h = 1.0e-4
    r = h * np.arange(1, 7)
    y = np.repeat(x[None], len(r) * 2, 0)
    y[:, i] = mid + np.r_[r, -r][:, None] * axis / 2
    y[:, j] = 2 * mid - y[:, i]
    z = s.ev(y)
    u, v = np.split(z[:, 1] * np.exp(z[:, 0] - z[0, 0]), 2)

    def derivative(a):
        return np.polynomial.polynomial.polyfit(r, np.log(abs(a)), 3)[1]

    slopes = np.array([derivative(u + v), derivative((u - v) / r)])
    target = s.rs / (s.d + np.array([-1.0, 1.0]))
    return dict(n=s.n, actual=slopes, target=target, residual=slopes - target)


if __name__ == "__main__":
    for k, n, p in [
        ("final", 54, "fits1"),
        ("virtual", 54, "virtual"),
        ("T32", 64, "fitt1"),
    ]:
        s = State(n)
        s.p[:] = read("release/data/" + p)["p"]
        out[k] = check(s)
        out[k]["cusp"] = cusp(s)
        print(k, out[k], flush=True)
    save("checks", out)
    for z in out.values():
        if "sym" in z:
            assert max(z["sym"], z["raiseError"]) < 1e-9 and z["grad"] < 1e-6
            assert z["energy"] < 0.005 and z["trace"] < 0.003
            assert (
                abs(
                    z["mad"]
                    - (-0.89592925568 if len(z["sign"]) == 7 else -1.1061025867)
                )
                < 1e-9
            )
    assert out["tiny"]["raising"] < 1e-12 and out["tiny"]["error"] < 1e-12
    assert max(out["localized"]) < 2e-12 and out["sampler"]["logRatioError"] < 1e-12
    z = out["cross"]
    assert (
        z["old"][0] * z["old"][-1] < 0
        and abs(z["old"][1]) < 1e-15
        and z["separation"] > 0.5
    )
    assert (
        abs(z["released"]) > 1e-10
        and abs(z["opposite"]) > 1e-10
        and abs(z["same"]) < 1e-16
    )
    assert z["rank2"] < 1e-11 and max(abs(t - 1) for t in z["near"]) < 1e-6
