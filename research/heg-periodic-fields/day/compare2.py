"""Signed bridge on independent strata. The projector and spin sectors must agree."""

import resource
import sys
import time

from bridge import endpoints, solve
from joint2 import trial
from plane import bank, data, np, out


def run(a, b, seed, per=384):
    seed, per = int(seed), int(per)
    meta = [data(k) for k in (a, b)]
    assert meta[0]["seed"] != meta[1]["seed"] and all(d["valid"] for d in meta)
    for key in ("n", "tw", "spin", "rs"):
        assert meta[0][key] == meta[1][key], key
    A, B = [trial(d, d["fit"]) for d in meta]
    np.testing.assert_array_equal(A.cell, B.cell)
    assert not A.domain and not B.domain, "Bridge assumes a common primitive cell"
    start = time.monotonic()
    rows = []
    for i, (name, s) in enumerate([(a, A), (b, B)]):
        np.testing.assert_array_equal(s.p, meta[i]["p"])
        x, y = bank("day/" + name)
        assert per <= x.shape[1]
        # Even subsampling with a random offset independently in each chain.
        rng = np.random.default_rng(seed + 500 + i)
        t = ((np.arange(per) + rng.random((len(x), 1))) * x.shape[1] / per).astype(int)
        ids = (np.arange(len(x))[:, None], t)
        v = y[ids]
        pot = v[:, :, 1] - v[:, :, 2]
        u = endpoints(A, B, x[ids].reshape(-1, s.n, 2), seed + i)
        rows.append(np.c_[u, pot.ravel()].reshape(len(x), -1, 11))
    f = solve(rows)
    cov = 0
    partial = []
    deleted = []
    for i, r in enumerate(rows):
        loo = np.array(
            [
                solve(
                    [
                        np.delete(w, j, axis=0) if k == i else w
                        for k, w in enumerate(rows)
                    ]
                )
                for j in range(len(r))
            ]
        )
        cov += (len(r) - 1) * np.cov(loo.T, ddof=0)
        deleted.append(loo[:, 2])
        partial.append((loo[:, 2].max() - loo[:, 2].min()))
    tab = np.c_[f, np.sqrt(cov.diagonal())]
    d = dict(
        a=a,
        b=b,
        seed=seed,
        samplesPerChain=per,
        seconds=time.monotonic() - start,
        peakKiB=resource.getrusage(0).ru_maxrss,
        result=tab,
        fields="energyA energyB AminusB overlap weightESS_A weightESS_B",
        cov=cov[:3, :3],
        gainDeleted=deleted,
        looGainRange=partial,
        changedEndpointSigns=[(r[:, :, 3:5] != r[:, :, 8:10]).sum() for r in rows],
        minmaxLogDensityRatio=[
            np.quantile(r[:, :, 5] - r[:, :, 0], [0, 1]) for r in rows
        ],
    )
    out("bridge_" + a + "_" + b, d)
    print(a, b, tab[2], f[3:], d["changedEndpointSigns"], d["seconds"], flush=True)


if __name__ == "__main__":
    run(*sys.argv[1:])
