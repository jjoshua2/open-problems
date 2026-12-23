"""128 direct control for Hungarian recoloring, with common even observables."""

import sys

from assign import Stripe
from common import State, bank, np, old, put
from evaluate import run
from waves import test


def diagnostic(a, sec):
    M, B = a.shape
    v = a - a.mean()
    ac = np.array(
        [np.mean(v[:, :-i] * v[:, i:]) / np.mean(v * v) for i in range(1, B // 2 + 1)]
    )
    tau = 1.0
    for t in ac.reshape(-1, 2).sum(1):
        if t <= 0:
            break
        tau += 2 * t

    def summary(x):
        r = x.mean(1)
        return np.r_[r.mean(), r.std(ddof=1) / np.sqrt(len(x))]

    across = B * a.mean(1).var(ddof=1) / a.var()
    return dict(
        mean=summary(a),
        lag=ac[:5],
        tau=tau,
        chainFactor=across,
        essPerSec=M * B / (tau * sec),
        chainESSPerSec=M * B / (across * sec),
        starts=summary(a[::2] - a[1::2]),
        time=summary(a[:, : B // 2] - a[:, B // 2 :]),
        span=np.ptp(a, axis=1),
    )


def mixing(x, s, sec):
    u = x.reshape(-1, 128, 2)
    k = State.colors(s, u)[1].reshape(x.shape[:2])
    z = np.exp(1j * np.pi * (u @ np.linalg.inv(s.unit))[:, :, 0])
    stripe = abs(z @ np.repeat([1.0, -1.0], 64) / 128) ** 2
    return dict(
        k=diagnostic(k, sec),
        distance=diagnostic(abs(k - 32.0), sec),
        stripe=diagnostic(stripe.reshape(k.shape), sec),
        hist=np.bincount(k.ravel(), minlength=65),
    )


def audit(s):
    x = bank("L1" + str(int(s.p[101])))[0][:, 0]
    rng = np.random.default_rng(9447)
    p = np.stack([rng.permutation(128) for a in x])
    idx = np.arange(len(p))[:, None]
    order, _ = s.colors(x)
    shuffled = x[idx, p] + rng.integers(-2, 3, x.shape) @ s.L
    rank, _ = s.colors(shuffled)
    assert np.array_equal(np.sort(order[:, :64], 1), np.sort(p[idx, rank][:, :64], 1))
    y, logq = s.redraw(x, rng)
    assert (
        abs(logq - 2 * (s.logc[s.colors(y)[1]] - s.logc[s.colors(x)[1]])).max() < 1e-10
    )
    # Exact eight-label Markov matrix for arbitrary full-support target.
    from itertools import combinations

    p = np.array(
        [
            1.0 / (5 * [1, 4, 6, 4, 1][sum(j >= 4 for j in i)] ** 2)
            for i in combinations(range(8), 4)
        ]
    )
    target = rng.random(len(p)) ** 2
    target /= target.sum()
    flux = np.minimum(np.outer(target, p), np.outer(p, target))
    K = flux / target[:, None]
    K += np.diag(1.0 - K.sum(1))
    assert abs(p.sum() - 1) < 1e-13
    assert abs(target @ K - target).max() < 1e-13
    return dict(permutations=len(x), targetError=abs(target @ K - target).max())


def launch(tw, count=128, repeat=0):
    s = Stripe(tw)
    assert count % 4 == 0 and count >= 8
    if repeat:
        key = f"extended{count}_1{tw}"
        a = run(s, key, 570000 + tw * 1000 + (repeat - 1) * 2000, 1300, count, 5, 0.18)
        a.update(method="assign")
        put(key, a)
        fresh = mixing(bank(key)[0], s, a["seconds"])
        put(
            "mix_" + key, dict(new=fresh, singleStar=test(128, key, "L1" + str(tw), tw))
        )
        print("stripe autocorrelation", fresh["stripe"]["tau"])
        return
    control = audit(s)
    key = "hung1" + str(tw)
    a = run(s, key, 560000 + tw * 1000, 540, count, 5, 0.18)
    a.update(method="assign", audit=control)
    put(key, a)
    b = "L1" + str(tw)
    s0 = mixing(bank(b)[0], s, old(b)["seconds"])
    s1 = mixing(bank(key)[0], s, a["seconds"])
    put("mix1" + str(tw), dict(original=s0, new=s1, singleStar=test(128, key, b, tw)))
    print("stripe autocorrelation", s0["stripe"]["tau"], s1["stripe"]["tau"])


if __name__ == "__main__":
    launch(*map(int, sys.argv[1:]))
