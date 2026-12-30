"""Leave the spin sector fixed and exchange unlike-spin coordinates.

The pair is drawn uniformly, independently of all coordinates. For this
involution only the target-density ratio enters the Metropolis decision.
"""

import numpy as np


def swap(x, i, j):
    xyz = x.reshape(len(x), -1, 3).copy()
    ix = np.arange(len(x))
    xyz[ix, i], xyz[ix, j] = xyz[ix, j], xyz[ix, i]
    return xyz.reshape(x.shape)


def accept(old, new, logu):
    if not np.isfinite([old, new, logu]).all():
        raise ValueError("nonfinite exchange")
    return logu < 2 * (new - old)


def exchanges(E, w, x, log, rng, count, record=None):
    audit = []
    for _ in range(count):
        i = rng.integers(E.nup, size=len(x))
        j = rng.integers(E.nup, E.n, size=len(x))
        y = swap(x, i, j)
        proposed, sign, *_ = E.run(w, y)
        assert (abs(sign) == 1).all()
        logu = np.log1p(-rng.random(len(x)))
        keep = accept(log, proposed, logu)
        if record is not None:
            for decision in (True, False):
                rows = np.flatnonzero(keep == decision)
                if len(rows) and decision not in record:
                    k = rows[0]
                    record[decision] = (
                        x[k].copy(),
                        y[k].copy(),
                        [i[k], j[k], log[k], proposed[k], logu[k], decision],
                    )
        audit.append(np.stack([i, j, log, proposed, logu, keep], axis=-1))
        x = np.where(keep[:, None], y, x)
        log = np.where(keep, proposed, log)
    return x, log, np.stack(audit)


def step(E, w, x, tau, rng, count, record=None):
    assert 0 <= count < 10
    x, _, a = E.sample(w, x, tau, 10, rng.integers(2**62), drift=1)
    x, l, b = E.sample(w, x, tau / 8, 10 - count, rng.integers(2**62), drift=0)
    assert np.isfinite(x).all() and np.isfinite(l).all()
    audit = None
    if count:
        x, l, audit = exchanges(E, w, x, l, rng, count, record)
    return x, l, [a, b], audit
