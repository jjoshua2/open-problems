"""Fresh broader auxiliary shifts on the same spatial samples, including paired errors."""

import sys
import resource
import time
from itertools import product

from plane import data, bank, np, out, State
from joint2 import trial
from locked import trial as winding
from run import stats


def run(key, seed):
    start = time.monotonic()
    d = data(key)
    assert d["valid"] and d["n"] == 128 and d["rs"] == 32
    X, Y = bank("day/" + key)
    x = X.reshape(-1, 128, 2)
    s = trial(d, d["fit"])
    assert not s.domain and s.elastic is None
    rng = np.random.Generator(np.random.Philox(seed))
    # Width overdispersion and a heavy second component protect the tails.
    sig = np.sqrt(2 / (s.n * s.p[0])) * 1.18
    choice = rng.random(len(x))
    cell = s.cell
    t = (
        rng.normal(size=(len(x), 2))
        * sig
        * np.where(choice < 0.84, 1.0, 2.0)[:, None]
        @ np.linalg.inv(cell)
    )
    t -= np.rint(t)
    mask = choice > 0.97
    t[mask] = rng.uniform(-0.5, 0.5, (mask.sum(), 2))
    u = t @ cell
    den = 0.03 * 2 * np.pi * sig**2 / np.linalg.det(cell)
    for h in np.array(list(product(range(-4, 5), repeat=2))):
        z = -0.5 * ((u + h @ cell) ** 2).sum(1) / sig**2
        den = den + 0.84 * np.exp(z) + 0.13 / 4 * np.exp(z / 4)
    a = rng.choice([-1, 0, 1], len(x), p=[0.15, 0.70, 0.15])
    y = Y.reshape(-1, 8)
    v = []
    err = 0.0
    for j in range(0, len(x), 512):
        sl = slice(j, j + 512)
        obs = []
        basis = s.basis.ev(x[sl], s.w) if s.fit else None
        for i in [-1, 0, 1]:
            pos = x[sl] + (i - a[sl, None, None]) * u[sl, None, :] * 0.5
            r = State.ev(s, pos, int(bool(i)))
            if basis is not None:
                r[:, 0] += basis[:, 0]
                r[:, 2] += basis[:, 1]
                r[:, 5:] += basis[:, 2:]
            if not j and i == -1:
                err = abs(s.ev(pos[:16], 1) - r[:16]).max()
                assert err < 1.0e-6
            obs.append(r)
        l, c, r = obs
        normal = np.logaddexp(
            np.log(0.7) + 2 * c[:, 0],
            np.log(0.15) + np.logaddexp(2 * l[:, 0], 2 * r[:, 0]),
        )
        w = l[:, 1] * r[:, 1] * np.exp(l[:, 0] + r[:, 0] - normal) / den[sl]
        t = 0.5 * (s.kinetic(l) + s.kinetic(r))
        v.append(
            np.c_[
                w,
                t + y[sl, 1] - y[sl, 2],
                t,
                t - s.K * (l[:, 5:] * r[:, 5:]).sum(1),
                y[sl, 4:],
            ]
        )
    z = np.vstack(v).reshape(Y.shape)
    elapsed = time.monotonic() - start

    def ratio(q):
        den = q[:, :, 0].sum(1)
        e = (q[:, :, 0] * q[:, :, 1]).sum(1)
        return np.r_[e.sum(), e.sum() - e] / np.r_[den.sum(), den.sum() - den]

    diff = ratio(z) - ratio(Y)
    tab = stats(z, d["draw"] + elapsed, s.m)
    info = {
        k: d[k]
        for k in [
            "rs",
            "p",
            "n",
            "tw",
            "spin",
            "fit",
            "valid",
            "seed",
            "chainCount",
            "count",
        ]
    }
    tag = "wide_" + key
    tab.update(
        **info,
        source=key,
        width=sig,
        auxSeed=seed,
        seconds=elapsed,
        peakKiB=resource.getrusage(0).ru_maxrss,
        densityCheck=err,
        change=[diff[0], np.std(diff[1:]) * np.sqrt(len(X) - 1)],
    )
    print(
        key,
        tab["E"],
        tab["balance"],
        tab["weightESS"],
        tab["wTail"][-1],
        tab["change"],
        elapsed,
        flush=True,
    )
    out(tag, tab)
    if d["spin"] == "polar" and d["fit"]:
        np.savez("work/day/" + tag + ".npz", x=X, rows=z)
        winding(tag, 128)


if __name__ == "__main__":
    for j, k in enumerate(sys.argv[1:]):
        run(k, 744000 + 100 * j)
