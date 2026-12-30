"""An exact Metropolis step using a reversible leapfrog proposal."""

import numpy as np


def trajectory(E, p, x, v, h):
    # E.run(level=1) returns gradients w.r.t. physical coordinates.
    def fields(y):
        l, s, g, _ = E.run(p, y, 1)
        if not (np.isfinite(l).all() and (abs(s) == 1).all() and np.isfinite(g).all()):
            raise ValueError("nonfinite force")
        return l, 2 * g

    start, g = fields(x)
    y = x.copy()
    w = v + 0.5 * h * g
    for i in range(10):
        y += h * w
        end, g = fields(y)
        w += (0.5 if i == 9 else 1) * h * g
    # Flip momentum so the map at fixed width is its own inverse.
    loga = 2 * (end - start) + 0.5 * ((v**2 - w**2).sum(1))
    if not np.isfinite(loga).all():
        raise ValueError("nonfinite Metropolis ratio")
    return y, -w, start, end, loga


def reverse_check(E, p, x, v, h):
    y, w, l, t, a = trajectory(E, p, x, v, h)
    z, u, back, r, b = trajectory(E, p, y, w, h)
    errors = np.array(
        [
            abs(z - x).max(),
            abs(u - v).max(),
            abs(l - r).max(),
            abs(t - back).max(),
            abs(a + b).max(),
        ]
    )
    assert errors.max() < 1e-6, errors
    return errors


def attempt(E, p, x, width, rng):
    v = rng.normal(size=x.shape)
    h = width * rng.uniform(0.9, 1.1, size=(len(x), 1))
    y, _, old, new, loga = trajectory(E, p, x, v, h)
    logu = np.log1p(-rng.random(len(x)))
    keep = logu < loga
    jump = ((x - y) ** 2).mean(1)
    return np.where(keep[:, None], y, x), np.stack(
        [h[:, 0], old, new, loga, logu, keep, jump], axis=-1
    )


def calibrate(E, p, x):
    assert x.shape == (48, 408)
    v = np.random.default_rng(1363060).normal(size=x.shape)
    trials = []
    for width in (1.1, 1.8, 2.6, 3.4):
        y, _, _, _, loga = trajectory(E, p, x, v, width)
        prob = np.exp(np.minimum(loga, 0))
        esjd = prob * ((y - x) ** 2).mean(1)
        trials.append([width, prob.mean(), esjd.mean()])
    eligible = [t for t in trials if t[1] >= 0.4]
    best = max(eligible, key=lambda t: t[2]) if eligible else trials[0]
    return best[0], trials, reverse_check(E, p, x[:4], v[:4], best[0])
