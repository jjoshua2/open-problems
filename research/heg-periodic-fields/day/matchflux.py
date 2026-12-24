"""Two-sided mixture estimates of pinned score identities across twists and nearby fits."""

import resource
import time
import sys

from scipy.special import expit
from scipy.optimize import brentq
from diagnose import batches
from plane import Plane, State, bank, np, out, data
from joint2 import envelope

groups = {
    "a10": ["twinP10", "againP10", "auditP10"],
    "a11": ["twinP11", "againP11", "langevinP11", "auditP11"],
    "b10": ["testP10", "verifyP10"],
    "b11": ["testP11", "verifyP11"],
}


def model(k):
    d = data(k)
    assert d["valid"] and d["n"] == 128 and d["spin"] == "polar" and d["rs"] == 32
    s = Plane(128, d["tw"], "polar", d["fit"])
    a = envelope(d, d["fit"])
    a.p[19:39] = 0
    a.p[42:72] = 0
    a.p[89:95] = 0
    return s, a


def evaluate(k):
    start = time.monotonic()
    x, y = bank("day/" + k)
    p = y[:, :, 1] - y[:, :, 2]
    t = data(k)["tw"]
    states = [model(g[0]) for g in groups.values()]
    targets = []
    for j, (s, a) in enumerate(states):
        if s.fit == data(k)["fit"] or s.tw == t:
            targets.append(j)
    output = []
    X = x.reshape(-1, 128, 2)
    for l in range(0, len(X), 512):
        z = X[l : l + 512]
        cache = {}
        values = []
        for j, (s, a) in enumerate(states):
            if j not in targets:
                values.append(np.zeros((len(z), 4)))
                continue
            if s.fit not in cache:
                cache[s.fit] = s.basis.ev(z, s.w), State.ev(a, z, 1)
            f, h = cache[s.fit]
            v = State.ev(s, z, 1)
            v[:, 0] += f[:, 0]
            v[:, 2] += f[:, 1]
            v[:, 5:] += f[:, 2:]
            g = v[:, 5:]
            pair = -s.K * (h[:, 2] + 2 * (g * h[:, 5:]).sum(1))
            kin = s.kinetic(v)
            bal = kin - s.K * (g * g).sum(1)
            values.append(np.c_[v[:, 0], pair, bal, kin])
        output.append(np.stack(values, axis=1))
    v = np.vstack(output).reshape(*y.shape[:2], 4, 4)
    v[:, :, :, 3] += p[:, :, None]
    j = next(i for i, a in enumerate(groups.values()) if k in a)
    err = abs(v[:, :, j, 2:] - y[:, :, [5, 4]]).max()
    assert err < 1.0e-4, err
    diag = {
        name: batches(v[:, :, j, i])
        for i, name in enumerate(["pair", "pinnedBalance", "pinnedEnergy"], 1)
    }
    out("blocking_" + k, diag)
    np.save("work/day/match_" + k + ".npy", v)
    print(k, "seconds", time.monotonic() - start, err, flush=True)


def estimate(a, b, held=False):
    i, j = [list(groups).index(k) for k in (a, b)]
    keys = [k for k in groups[a] + groups[b] if not (held and k.startswith("twin"))]
    x = [np.load("work/day/match_" + k + ".npy")[:, :, [i, j]] for k in keys]
    masks = [np.full(q.shape[:2], k in groups[b]) for q, k in zip(x, keys)]
    z = np.concatenate([v.reshape(-1, 2, 4) for v in x])
    mask = np.concatenate([v.ravel() for v in masks])
    u = z[:, 0, 1:]
    v = z[:, 1, 1:]
    g = mask.mean()
    f = 1 - g
    lr = 2 * (z[:, 1, 0] - z[:, 0, 0])
    c = brentq(lambda q: expit(lr - q).mean() - g, lr.min() - 30, lr.max() + 30)
    p = expit(lr - c)
    q = 1 - p
    w = p * q
    A = (q @ u) / q.sum()
    B = (p @ v) / p.sum()
    # Include the estimated log normalizer in both influence functions.
    h = (p - g) / w.mean()
    ia = (q[:, None] * (u - A) + h[:, None] * (w @ (u - A) / len(w))) / f
    ib = (p[:, None] * (v - B) - h[:, None] * (w @ (v - B) / len(w))) / g
    r = u[~mask].mean(0)
    t = v[mask].mean(0)
    ra = (u - r) * (~mask)[:, None] / f
    rb = (v - t) * mask[:, None] / g
    h0 = np.stack([ra, rb, ia, ib, ib - ia, rb - ra - ib + ia], axis=1)
    tab = np.stack([r, t, A, B, B - A, t - r - B + A])
    error = np.zeros_like(tab)
    blocks = {n: np.zeros_like(tab) for n in (128, 256, 512)}
    l = 0
    for y in x:
        m, n = y.shape[:2]
        v = h0[l : l + m * n].reshape(m, n, *tab.shape)
        for size, variance in blocks.items():
            # Equal batches per chain, including a partial last batch by
            # adjusting the batch edges. Weight the means by batch size.
            nblocks = n // size
            parts = np.array_split(v, nblocks, axis=1)
            z = np.concatenate([a.sum(1) * nblocks / n for a in parts])
            variance += z.var(0, ddof=1) / len(z) * (m * n / len(p)) ** 2
        u = v.mean(1)
        error += u.var(0, ddof=1) / m * (m * n / len(p)) ** 2
        l += m * n
    assert l == len(p)
    result = dict(
        keys=keys,
        count=[int((~mask).sum()), int(mask.sum())],
        fractionOverlap=w.mean() / (f * g),
        rangeLR=np.quantile(lr, [0, 0.005, 0.5, 0.995, 1]),
        fractionA=q.mean() ** 2 / np.mean(q * q),
        fractionB=p.mean() ** 2 / np.mean(p * p),
        blockSE={str(k): np.sqrt(v) for k, v in blocks.items()},
        columns=["pair", "pinnedBalance", "pinnedEnergy"],
        rows=[
            "rawA",
            "rawB",
            "matchedA",
            "matchedB",
            "pairedBminusA",
            "rawDifferenceMinusPaired",
        ],
        estimates=np.stack([tab, np.sqrt(error)], axis=2),
    )
    print(
        a,
        b,
        result["fractionOverlap"],
        result["estimates"][:, :, 0].round(2),
        flush=True,
    )
    return result


if __name__ == "__main__":
    start = time.monotonic()
    if "--reuse" not in sys.argv:
        for keys in groups.values():
            for k in keys:
                evaluate(k)
    result = {
        a + "_" + b: estimate(a, b)
        for a, b in [("a10", "a11"), ("b10", "b11"), ("a10", "b10"), ("a11", "b11")]
    }
    for t in ("10", "11"):
        result["held" + t] = estimate("a" + t, "b" + t, True)
    duration = time.monotonic() - start
    memory = resource.getrusage(0).ru_maxrss
    if "--reuse" in sys.argv:
        meta = data("matchedFlux")
        duration += meta["seconds"]
        memory = max(memory, meta["peakKiB"])
    out(
        "matchedFlux",
        dict(
            result=result,
            seconds=duration,
            peakKiB=memory,
        ),
    )
