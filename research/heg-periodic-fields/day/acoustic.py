"""Finite-step acoustic test on independent chains, with mode ablations."""

import sys
import time
import resource
from elastic import Elastic
from gram import gram
from plane import data, out, np, bank
from fit2 import estimate


def train(tag, keys, ridge=0.095, rate=0.84, limit=0.20):
    start = time.monotonic()
    d = data(keys[0])
    fit = d["fit"]
    parent = data(fit)
    assert "elastic" not in parent and d["rs"] == 32
    anis = d["spin"] == "pure"
    b = Elastic(d["n"], anis)
    nf = len(b.names)
    K = 5.0e5 / (d["n"] * d["rs"] ** 2)
    metric = np.zeros((nf, nf))
    beta = []
    halves = []
    cov = []
    for key in keys:
        a = data(key)
        for k in ("n", "spin", "rs", "fit"):
            assert d[k] == a[k]
        assert a["valid"]
        x, y = bank("day/" + key)
        v = []
        xx = x.reshape(-1, d["n"], 2)
        for j in range(0, len(xx), 128):
            q = b.ev(xx[j : j + 128])
            metric += gram(q[:, :, 2:]) * (K / (len(xx) * len(keys)))
            v.append(q[:, :, 0].copy())
        v = np.vstack(v)
        e = y[:, :, 4].ravel()
        v -= v.mean(0)
        cov.append(v.T @ v / len(v))
        beta.append(v.T @ (e - e.mean()) / len(v))
        halves.append(
            [
                z.T @ (r - r.mean()) / len(r)
                for z, r in zip(np.split(v, 2), np.split(e, 2))
            ]
        )
    beta = np.mean(beta, 0)
    cov = np.mean(cov, 0)
    h0, h1 = np.mean(halves, 0)
    names = b.names

    def choose(mode):
        if mode == "density":
            return np.array([k[0] == "D" for k in names])
        if mode == "isotropic":
            return np.array([k[3] == "0" for k in names])
        if mode == "transverse":
            return np.array(["T" in k for k in names])
        return np.ones(nf, bool)

    base = {
        k: parent[k]
        for k in ["n", "spin", "rs", "basis", "names", "w", "params"]
        if k in parent
    }
    for mode in ["density", "transverse"] + (["isotropic"] if anis else []) + ["full"]:
        take = choose(mode)
        H = metric[np.ix_(take, take)]
        valid = H.diagonal() > 1.0e-14
        take[np.where(take)[0][~valid]] = False
        H = metric[np.ix_(take, take)]

        def solve(g):
            w = np.zeros(nf)
            w[take] = -np.linalg.solve(H + ridge * np.diag(H.diagonal()), g[take])
            return w * min(rate, limit / np.sqrt(w @ cov @ w))

        w, u, v = map(solve, [beta, h0, h1])
        info = dict(
            **base,
            parent=fit,
            train=keys,
            ridge=ridge,
            rate=rate,
            limit=limit,
            mode=mode,
            elastic=dict(anis=anis, names=names, w=w),
            pred=-2 * beta @ w - w @ metric @ w,
            cross=-beta @ (u + v) - u @ metric @ v,
            heldHalf=-h0 @ v - h1 @ u - (v @ metric @ v + u @ metric @ u) / 2,
            halfCosine=(u @ metric @ v) / np.sqrt((u @ metric @ u) * (v @ metric @ v)),
            sd=np.sqrt(w @ cov @ w),
            seconds=time.monotonic() - start,
            peakKiB=resource.getrusage(0).ru_maxrss,
        )
        out(tag + mode, info)
        print(
            tag,
            mode,
            info["pred"],
            info["heldHalf"],
            info["sd"],
            info["seconds"],
            flush=True,
        )


def score(fit, key):
    d = data(key)
    f = data(fit)
    assert (
        key not in f["train"]
        and d["valid"]
        and d["rs"] == 32
        and d["spin"] == f["spin"]
    )
    b = Elastic(d["n"], f["elastic"]["anis"])
    x, y = bank("day/" + key)
    # Fixed incremental correction on top of the sampled state. Different parents
    # are allowed for testing a frozen response, not an absolute target energy.
    w = np.array(f["elastic"]["w"])
    assert b.names == f["elastic"]["names"]
    if d["fit"] and "elastic" in data(d["fit"]):
        assert d["fit"] == fit
        w = -w
    val = np.concatenate([b.ev(z, w) for z in x])
    r = estimate(y, val, 5.0e5 / (d["n"] * d["rs"] ** 2))
    r.update(parent=d["fit"], trainedParent=f["parent"], reverse=d["fit"] == fit)
    print(fit, key, r["gain"], r["ESS"], r["tail"], flush=True)
    out("response_" + fit + "_" + key, r)


if __name__ == "__main__":
    c, k, *rest = sys.argv[1:]
    if c == "train":
        train(k, rest)
    elif c == "score":
        for a in rest:
            score(k, a)
    else:
        raise ValueError(c)
