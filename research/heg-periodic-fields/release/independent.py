"""Separate NumPy evaluation of the entire twice-fitted BCC state at frozen points."""

import math
from itertools import product

import numpy as np
from check import bcc_orb
from run import State, read, save
from scipy.special import erfc


def potential(x, L):
    n = len(x)
    a = 3.73 / L
    v = x[:, None] - x
    v -= np.rint(v / L) * L
    V = -n * a / np.sqrt(np.pi) - n * n * np.pi / (2 * a * a * L**3)
    for p in np.array(list(product(range(-2, 3), repeat=3))):
        r = np.linalg.norm(v + p * L, axis=2)
        r = r[r > 0]
        V += 0.5 * (erfc(a * r) / r).sum()
    q = np.array(list(product(range(-10, 11), repeat=3))) * 2 * np.pi / L
    q = q[np.linalg.norm(q, axis=1) > 0]
    t = np.sum(q * q, 1)
    V += (
        2
        * np.pi
        / L**3
        * np.sum(np.exp(-t / (4 * a * a)) / t * abs(np.exp(1j * q @ x.T).sum(1)) ** 2)
    )
    return 1e6 * V / (90 * n)


t, w = np.polynomial.legendre.leggauss(19)
sines = np.sqrt((1 + t) / 2)
cosines = np.sqrt((1 - t) / 2)


def signedlog(s, x):
    p = s.p
    O = bcc_orb(s, x)
    # Direct Euler-rotated orbitals, without pencil scaling.
    a = np.stack([cosines, -sines, sines, cosines], 1).reshape(-1, 2, 2)
    det = 0.5 * math.fsum(
        np.linalg.det(
            (a[:, :, None, :, None] * O.reshape(2, 27, 2, 27)).reshape(-1, 54, 54)
        )
        * w
    )
    v = x[:, None] - x
    L = s.L[0, 0]
    v -= L * np.rint(v / L)
    r = np.linalg.norm(v, axis=2)
    r[np.diag_indices(len(x))] = 100.0
    u = r[:, :, None] / [0.85, 1.2, 1.6, 2.15, 2.65, 3.04]
    J = 0.5 * (np.maximum(1 - u, 0) ** 4 * (1 + 4 * u) @ p[1:7]).sum()
    J -= 0.5 * 45 * 1.3 / 6 * (np.maximum(1 - r / 1.3, 0) ** 6).sum()
    v = v / 3
    r2 = (r / 3) ** 2
    h = np.maximum(1 - r2, 0) ** 3
    y = r2 - 0.42

    def features(tensor):
        U = tensor * h[:, :, None]
        W = U * y[:, :, None]

        def dot(A, B):
            return (A.sum(1) * B.sum(1)).sum() - (A * B).sum()

        return np.array([dot(U, U), dot(U, W), dot(W, W)])

    dip = features(v)
    q = v[:, :, :, None] * v[:, :, None, :]
    quad = features((q - r2[:, :, None, None] * np.eye(3) / 3).reshape(54, 54, 9))
    for i, scale, offset in [(13, 1.0, 33), (36, 2.0, 66)]:
        f = (
            0.5 * (h * np.polynomial.polynomial.polyval(y, p[i : i + 5])).sum()
            + p[offset]
            + p[i + 10 : i + 13] @ dip
        )
        if i == 36:
            f += p[56:59] @ quad
        f /= scale
        b = f / np.hypot(f, 1.0)
        J += scale * (np.arcsinh(f) + b**3 / 6 + (7 * b**5 / 40 if i == 36 else 0.0))
    return np.sign(det), J + np.log(abs(det))


def test(s, x):
    a = s.ev(x, 2)[0]
    V = potential(x, s.L[0, 0])
    sign, u = signedlog(s, x)
    assert sign == a[1] and abs(u - a[0]) < 1e-9 and abs(V - a[4]) < 1e-6, (
        sign,
        a[:5],
        u,
        V,
    )

    def fd(h):
        l, r = np.split(
            np.array(
                [
                    signedlog(s, y)
                    for y in (x.ravel() + h * np.r_[np.eye(162), -np.eye(162)]).reshape(
                        -1, 54, 3
                    )
                ]
            ),
            2,
        )
        assert (l[:, 0] == sign).all() and (r[:, 0] == sign).all()
        return np.r_[
            V - 5e5 / (54 * 90**2) * np.expm1(np.r_[l[:, 1], r[:, 1]] - u).sum() / h**2,
            (l[:, 1] - r[:, 1]) / (2 * h),
        ]

    vals = (4 * fd(0.0007) - fd(0.0014)) / 3
    diff = dict(
        sign=sign,
        log=abs(u - a[0]),
        energy=vals[0],
        localError=abs(vals[0] - a[4] - s.kinetic(a[None])[0]),
        gradient=abs(vals[1:] - a[5:]).max(),
        potential=abs(V - a[4]),
    )
    print(diff, flush=True)
    return diff


if __name__ == "__main__":
    s = State()
    s.p[:] = read("release/data/fits1")["p"]
    X = np.load("work/confirm.npz")["x"]
    out = [
        test(s, X[i, j] + d)
        for i, j, d in [(0, 0, 0.0), (1, 111, [0.03, 0.08, -0.07]), (7, -1, 0.0)]
    ]
    save("independent", out)
    assert (
        max(a["localError"] for a in out) < 0.005
        and max(a["gradient"] for a in out) < 1.0e-6
    )
