"""Fit a continuous radial log-correction once at 64, score without tuning."""

import sys

from common import State, bank, get, np, put
from fit_charge import estimate


def basis(n):
    s = State(n)
    B = 2 * np.pi * np.linalg.inv(s.L.T)
    grid = np.array(
        [(i, j) for i in range(20) for j in range(-19, 20) if (i, j) > (0, 0)]
    )
    q = grid @ B
    k = np.linalg.norm(q, axis=1)
    q, k = q[k < 3], k[k < 3]
    # Cardinal hats at .5,1,...2.5. Extend the first coefficient to zero q.
    a = np.maximum(0, 1 - np.abs(np.maximum(k[:, None] * 2, 1) - np.arange(1, 6)))
    return q, a / (n * k[:, None] ** 1.5)


def values(x, coef=None):
    n = x.shape[2]
    q, A = basis(n)
    if coef is not None:
        A = A @ np.array(coef)[:, None]
    x = x.reshape(-1, n, 2)
    v = np.zeros((len(x), A.shape[1], 2 + 2 * n))
    for i in range(0, len(x), 64):
        f = np.exp(1j * x[i : i + 64] @ q.T)
        r = f.sum(1)
        v[i : i + 64, :, 0] = abs(r) ** 2 @ A
        h = -2 * (f * r[:, None].conj()).imag
        g = h @ (A[:, :, None] * q[:, None, :]).reshape(len(q), -1)
        v[i : i + 64, :, 2:] = (
            g.reshape(len(f), n, -1, 2).transpose(0, 2, 1, 3).reshape(len(f), -1, 2 * n)
        )
    return v


def train():
    x, y = bank("T32")
    v = values(x)
    g = v[:, :, 2:]
    e = y[:, :, 4].ravel()
    f = v[:, :, 0]
    H = State(64).K * (g @ g.transpose(0, 2, 1)).mean(0)
    b = f.T @ (e - e.mean()) / len(e)
    c = -np.linalg.solve(H + 0.1 * np.diag(H.diagonal()), b)
    c *= min(0.85, 0.25 / np.std(f @ c))
    np.testing.assert_allclose(
        (v.transpose(0, 2, 1) @ c)[:4], values(x[:1, :4], c)[:, 0], atol=1e-11
    )
    a = dict(coef=c, train="T32", prediction=-2 * b @ c - c @ H @ c, sd=np.std(f @ c))
    put("radial", a)
    print(a, flush=True)


def score(keys):
    c = get("radial")["coef"]
    out = {}
    for k in keys:
        assert k != "T32"
        x, y = bank(k)
        n = x.shape[2]
        rs = int(k[1:]) if k in ("T30", "T31", "T33") else 32
        v = values(x, c)[:, 0] * np.sqrt(rs / 32)
        out[k] = estimate(y, v, State(n, rs=rs).K)
        print(k, out[k], flush=True)
    put("radial" + keys[-1], out)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        train()
    else:
        score(sys.argv[1:])
