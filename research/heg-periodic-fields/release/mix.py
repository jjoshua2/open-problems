"""Conditional localized heat bath, corrected by the full determinant."""

import numpy as np
from run import State, read, save
from scipy.special import gammaln


def refresh(s, x, rng, keep):
    # Freeze the ambiguous A/B rows. Fix the up count in the rest and
    # sample a conditional coloring using the perfect-localization mass.
    m = s.m
    h = m - keep
    N = len(x)
    rank, k = s.colors(x)
    a, b = rank[:, :h], rank[:, -h:]
    u = (a < m).sum(1) + (b < m).sum(1)
    base = k - (b < m).sum(1)
    i = np.arange(h + 1)
    lc = gammaln(h + 1) - gammaln(i + 1) - gammaln(h - i + 1)
    j = u[:, None] - i
    logit = lc + lc[j.clip(0, h)] - 2 * s.logc[base[:, None] + i]
    logit[(j < 0) | (j > h)] = -np.inf
    cdf = np.exp(logit - logit.max(1, keepdims=True)).cumsum(1)
    v = (cdf < rng.random((N, 1)) * cdf[:, [-1]]).sum(1)
    t = rng.random((N, 2, h)).argsort(2) < np.stack([u - v, v], 1)[:, :, None]
    spin = np.broadcast_to(np.arange(2 * m) < m, (N, 2 * m)).copy()
    idx = np.arange(N)[:, None]
    spin[idx, a] = t[:, 0]
    spin[idx, b] = t[:, 1]
    y = x[idx, np.argsort(~spin, axis=1, kind="stable")]
    return y, 2 * (s.logc[base + v] - s.logc[k])


def compare(key):
    info = read("release/data/" + key)
    a = info["spec"]
    s = State(a["n"], tw=a["tw"])
    s.p[:] = info["p"]
    x = np.load("work/" + key + ".npz")["x"][:, ::6].reshape(-1, s.n, 2)
    z = s.ev(x)[:, 0]
    k = s.colors(x)[1]
    rng = np.random.default_rng(5092)
    rows = []
    for keep in [0, s.m // 8, s.m // 4, s.m // 2]:
        y, q = refresh(s, x, rng, keep)
        ell = 2 * (s.ev(y)[:, 0] - z) + q
        w = np.exp(np.minimum(0, ell))
        l = s.colors(y)[1]
        # Even statistic avoids counting a pure spin reversal as progress.
        jump = (abs(l - s.m / 2) - abs(k - s.m / 2)) ** 2
        parts = np.stack([w, w * jump], 1).reshape(16, -1, 2).mean(1)
        rows.append(
            dict(keep=keep, accept_jump=np.c_[parts.mean(0), parts.std(0, ddof=1) / 4])
        )
    return rows


if __name__ == "__main__":
    import sys

    out = {k: compare(k) for k in sys.argv[1:]}
    print(out)
    save("mix", out)
