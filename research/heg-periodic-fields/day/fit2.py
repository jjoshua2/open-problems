"""Fit the charge basis on pinned chains and score via signed translational IBP."""

import resource
import sys
import time

from densities import Basis
from plane import bank, data, np, out


def load(k):
    return bank(
        k
        if k in ["Trepeat", "T32", "hung10", "hung11", "extended224_11"]
        else "day/" + k
    )


def estimate(y, f, K):
    w, e = y[:, :, 0], y[:, :, 1]
    u = f[:, 0].reshape(w.shape)
    a = np.exp(2 * (u - u.max()))
    cost = K * (f[:, 2:] ** 2).sum(1).reshape(w.shape)

    def avg(a, b):
        x = (a * b).sum(1)
        t = b.sum(1)
        return np.r_[x.sum(), x.sum() - x] / np.r_[t.sum(), t.sum() - t]

    def stat(j):
        return np.r_[j[0], j[1:].std() * np.sqrt(len(w) - 1)]

    e0 = avg(e, w)
    e1 = avg(e + cost, w * a)
    return dict(
        gain=stat(e0 - e1),
        energy=stat(e1),
        pin=stat(avg(y[:, :, 4], a * 0 + 1) - avg(y[:, :, 4] + cost, a)),
        cost=stat(avg(cost, w * a)),
        std=u.std(),
        ESS=a.mean() ** 2 / (a * a).mean(),
        max=a.max() / a.mean(),
        signed=(a * w).mean() ** 2 / ((a * w) ** 2).mean(),
        tail=abs(w * a / (w * a).mean()).max(),
    )


def score(k, fit):
    x, y = load(k)
    assert np.all(np.ptp(y[:, :, 4], axis=1) > 0), f"Immobile chain in {k}"
    n = x.shape[2]
    d = data(fit)
    b = Basis(n, **d["basis"])
    assert d["names"] == b.names
    w = np.array(d["w"])
    if k not in ["Trepeat", "T32", "hung10", "hung11", "extended224_11"]:
        a = data(k)
        assert a["spin"] == d["spin"] and a["rs"] == 32
        if a["fit"]:
            parent = data(a["fit"])
            assert parent["names"] == b.names
            w -= parent["w"]
    f = np.concatenate([b.ev(z, w) for z in np.array_split(x, len(x))])
    val = estimate(y, f, 5e5 / (n * 32**2))
    print("estimate", k, fit, val, flush=True)
    out("score_" + k + "_" + fit, val)
    return val


def train(k, tag, ridge=0.07, limit=0.34, rate=0.82, cut=1.3, mesh=64):
    start = time.monotonic()
    x, y = load(k)
    assert np.all(np.ptp(y[:, :, 4], axis=1) > 0), f"Immobile chain in {k}"
    n = x.shape[2]
    spec = dict(cut=float(cut), mesh=int(mesh))
    b = Basis(n, **spec)
    info = data(k) if k != "T32" else dict(fit=None, spin="pure", rs=32)
    assert info["rs"] == 32
    par = info["fit"]
    nf = len(b.names)
    H = np.zeros((nf, nf))
    features = []
    K = 5e5 / (n * 32**2)
    for z in np.array_split(x.reshape(-1, n, 2), max(1, x.shape[0] * x.shape[1] // 64)):
        f = b.ev(z)
        g = f[:, :, 2:]
        H += (g @ g.transpose(0, 2, 1)).sum(0)
        features.append(f[:, :, 0].copy())
    vals = np.vstack(features)
    e = y[:, :, 4].ravel()
    H *= K / len(vals)
    beta = vals.T @ (e - e.mean()) / len(e)
    assert H.diagonal().min() > 1.0e-10
    ridge, rate, limit = map(float, [ridge, rate, limit])
    R = H + ridge * np.diag(H.diagonal())
    dw = -np.linalg.solve(R, beta)
    factor = min(rate, limit / (vals @ dw).std())
    dw *= factor
    w = dw.copy()
    if par:
        p = data(par)
        assert p["basis"] == spec and p["names"] == b.names
        w += p["w"]
    halves = []
    for v, u in zip(np.split(vals, 2), np.split(e, 2)):
        halves.append(-np.linalg.solve(R, v.T @ (u - u.mean()) / len(u)) * factor)
    a, c = halves
    result = dict(
        train=k,
        n=n,
        spin=info["spin"],
        parent=par,
        rs=32,
        basis=spec,
        names=b.names,
        w=w,
        ridge=ridge,
        limit=limit,
        rate=rate,
        factor=factor,
        std=(vals @ dw).std(),
        pred=-2 * dw @ beta - dw @ H @ dw,
        halfCosine=(a @ H @ c) / np.sqrt((a @ H @ a) * (c @ H @ c)),
        seconds=time.monotonic() - start,
        peakKiB=resource.getrusage(0).ru_maxrss,
    )
    print(
        "fit",
        tag,
        {k: v for k, v in result.items() if k not in ["names", "w"]},
        flush=True,
    )
    out(tag, result)


if __name__ == "__main__":
    if sys.argv[1] == "train":
        train(*sys.argv[2:])
    elif sys.argv[1] == "score":
        for k in sys.argv[3:]:
            score(k, sys.argv[2])
    else:
        raise ValueError(sys.argv)
