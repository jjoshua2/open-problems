"""Pair opposite domain cosets, centering the proposal at charge registry."""

from itertools import product
import sys
import resource
import time

from plane import data, bank, np, out
from joint2 import trial
from run import meanerr


def combine(terms, p):
    # terms[coset,anchor,configuration,(log|psi|,sign,T)]
    log = terms[:, :, :, 0]
    coef = terms[:, :, :, 1] * np.exp(log - log.max(axis=(0, 1)))
    den = (coef**2 * np.array([0.11, 0.78, 0.11])[None, :, None]).sum((0, 1))

    def pair(a, b):
        w = coef[a, 0] * coef[b, 2] / den
        wt = 0.5 * w * (terms[a, 0, :, 2] + terms[b, 2, :, 2])
        if terms.shape[-1] == 3:
            return np.c_[w, wt]
        # Endpoint gradients have already been multiplied by sqrt(K).
        cross = (terms[a, 0, :, 3:] * terms[b, 2, :, 3:]).sum(1)
        return np.c_[w, wt, wt - w * cross]

    return (
        np.stack([pair(0, 0) + pair(1, 1), pair(0, 1) + pair(1, 0)], axis=1)
        / p[:, None, None]
    )


def test(key, seed, kinetic=False):
    start = time.monotonic()
    d = data(key)
    assert d["valid"]
    s = trial(d, d["fit"])
    X, Y = bank("day/" + key)
    n = s.n
    x = X.reshape(-1, n, 2)
    rng = np.random.Generator(np.random.Philox(seed))
    cell = s.unit
    width = 1.23 * np.sqrt(2 / (n * s.p[0]))
    t = rng.normal(size=(len(x), 2)) * width @ np.linalg.inv(cell)
    t -= np.rint(t)
    mask = rng.random(len(t)) < 0.05
    t[mask] = rng.uniform(-0.5, 0.5, (mask.sum(), 2))
    u = t @ cell
    p = sum(
        np.exp(-0.5 * ((u + j @ cell) ** 2).sum(1) / width**2)
        for j in np.array(list(product(range(-3, 4), repeat=2)))
    )
    p = 0.95 * p + 0.05 * 2 * np.pi * width**2 / np.linalg.det(cell)
    m = len(s.reps)
    g = rng.integers(1, m, size=len(x))
    anchor = rng.choice([-1, 0, 1], size=len(x), p=[0.11, 0.78, 0.11])
    values = []
    symmetry = 0
    for j in range(0, len(x), 512):
        sl = slice(j, j + 512)
        shift = s.reps[g[sl], None, :]
        a = []
        for z in [x[sl], x[sl] + shift]:
            q = []
            for i in [-1, 0, 1]:
                pos = z + (i - anchor[sl, None, None]) * u[sl, None, :] * 0.5
                v = s.ev(pos, int(i != 0))
                el = np.c_[v[:, :2], s.kinetic(v)]
                if kinetic:
                    el = np.c_[el, np.sqrt(s.K) * v[:, 5:]]
                q.append(el)
            a.append(q)
        f = np.array(a)
        val = combine(f, p[sl])
        if j == 0:
            symmetry = abs(combine(f[::-1], p[sl]) - val).max()
            assert symmetry < 1.0e-7
        values.append(val)
    v = np.vstack(values).reshape(*X.shape[:2], 2, 3 if kinetic else 2)
    v[:, :, 1] *= m - 1
    v[:, :, :, 1] += v[:, :, :, 0] * (Y[:, :, 1] - Y[:, :, 2])[:, :, None]
    a, b = v.sum(2)[:, :, :2].transpose(2, 0, 1)

    def ratio(b, a):
        y = b.sum(1)
        x = a.sum(1)
        return np.r_[y.sum(), y.sum() - y] / np.r_[x.sum(), x.sum() - x]

    def stat(v):
        return [v[0], v[1:].std() * np.sqrt(len(v) - 1)]

    E = ratio(b, a)
    E0 = ratio(v[:, :, 0, 1], v[:, :, 0, 0])
    original = ratio(Y[:, :, 0] * Y[:, :, 1], Y[:, :, 0])
    influence = (b - a * E[0]) / a.mean()
    time1 = time.monotonic() - start
    result = dict(
        source=key,
        seed=seed,
        period=s.domainP,
        width=width,
        draws=len(x),
        E=stat(E),
        diagonal=stat(E0),
        offcenterShift=stat(E - E0),
        offcenterNorm=stat(ratio(v[:, :, 1, 0], a)),
        oldMinusNew=stat(original - E),
        weightESS=a.mean() ** 2 / (a * a).mean(),
        oldESS=d["weightESS"],
        wTail=np.quantile(abs(a / a.mean()), [0.95, 0.99, 1]),
        negative=(a < 0).mean(),
        influenceVariance=influence.var(),
        chains=b.sum(1) / a.sum(1),
        starts=meanerr(influence[::2].mean(1) - influence[1::2].mean(1)),
        time=meanerr(np.subtract(*np.split(influence, 2, 1)).mean(1)),
        seconds=time1,
        peakKiB=resource.getrusage(0).ru_maxrss,
        symmetry=symmetry,
    )
    if kinetic:
        from diagnose import batches

        result["balance"] = stat(ratio(v[:, :, :, 2].sum(2), a))
        result["blocks"] = batches(influence)
        assert np.isfinite(v).all()
    # Keep remeasured weights for phase observables, including signs. Do not
    # divide by tiny individual denominators to create a new local energy.
    np.savez("work/day/paired_" + key + ".npz", x=X, rows=np.stack([a, b], axis=2))
    out("paired_" + key, result)
    print(
        key,
        result["E"],
        result["offcenterShift"],
        result["weightESS"],
        result["wTail"],
        time1,
        flush=True,
    )


if __name__ == "__main__":
    for j, k in enumerate(sys.argv[1:]):
        test(k, 743000 + 100 * j)
