"""One move of all electrons at once: drift along the gradient, a random step, and an accept or reject step that keeps psi^2."""
import numpy as np


def drift(g, t):
    """gradient, limited electron by electron (Umrigar, Nightingale and Runge 1993)"""
    v = g.reshape(len(g), -1, 2)
    v2 = (v * v).sum(-1, keepdims=True) + 1e-300
    return (v * (np.sqrt(1 + 2 * v2 * t) - 1) / (v2 * t)).reshape(len(g), -1)


def move(S, x, s, t, rng, fixed_node):
    """s: log, sign, gradient, energy at x. Returns the new x and s, the acceptance probability, and which proposals kept the sign."""
    f = drift(s[2], t)
    y = x + t * f + np.sqrt(t) * rng.normal(size=x.shape)
    r = S(y)
    b = drift(r[2], t)
    lr = 2 * (r[0] - s[0]) + (((y - x - t * f) ** 2).sum(1) - ((x - y - t * b) ** 2).sum(1)) / (2 * t)
    same = r[1] == s[1]
    p = np.exp(np.minimum(lr, 0)) * (same if fixed_node else 1)
    ok = rng.uniform(size=len(x)) < p
    return np.where(ok[:, None], y, x), [np.where(ok if a.ndim == 1 else ok[:, None], b, a) for a, b in zip(s, r)], p, same


def walkers(start, W, rng):
    x = np.load(start)['x'].astype(float)
    x = x.reshape(-1, x.shape[-1])
    return x[rng.permutation(len(x))[:W]] if len(x) >= W else x[rng.integers(len(x), size=W)]
