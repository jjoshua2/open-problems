"""Density response on frozen 32 nodes. A different residual solve at each target."""

import time
import resource
import sys
import numpy as np

from joint2 import envelope, State
from fit2 import estimate
from plane import bank, data, out


def shifted(f, r, dw):
    p = np.array(f["params"])
    names = f["names"]
    m = np.array([a.startswith("pair_") for a in names])
    assert m.any() and not m.all()
    # The scalar pair coefficients in a polarized state add the two blocks.
    p[1:19] *= np.sqrt(r / 32)
    p[1:10] += dw[:9]
    w = np.array(f["w"]) * (np.sqrt(r / 32) + np.where(m, dw[9], dw[10]))
    return dict(
        rs=r, spin=f["spin"], n=f["n"], params=p, w=w, names=names, basis=f["basis"]
    )


def moments(x, d, f):
    s = envelope(d, d["fit"])
    assert s.rs == 32 and s.elastic is None and s.domain is None and list(s.p) == d["p"]
    assert np.array_equal(s.w, f["w"])
    z = State.ev(s, x)
    v = []
    for i in range(1, 10):
        u = s.p[i]
        s.p[i] += 1
        a = State.ev(s, x) - z
        s.p[i] = u
        v.append(np.c_[a[:, 0], a[:, 5:]])
    s.rs += 1
    q = State.ev(s, x) - z
    s.rs -= 1
    cusp = np.c_[q[:, 0], q[:, 5:]]
    for k in ["pair", "tri"]:
        a = s.basis.ev(
            x, s.w * np.array([name.startswith(k + "_") for name in f["names"]])
        )
        v.append(np.c_[a[:, 0], a[:, 2:]])
    h = np.stack(v, axis=1)
    pair = s.p[1:10] + s.p[10:19] * (s.spin in ["gasP", "polar"])
    base = np.einsum("i,rij->rj", np.r_[pair, 1.0, 1.0], h)
    return h, cusp, base


def solve(tag, keys):
    start = time.monotonic()
    f = data(data(keys[0])["fit"])
    assert f["rs"] == 32
    n = f["n"]
    targets = [30, 31, 33]
    ridge = 0.08
    rate = 0.85
    accum = {r: [] for r in targets}
    for key in keys:
        d = data(key)
        assert d["valid"] and d["fit"] == data(keys[0])["fit"]
        X, Y = bank("day/" + key)
        take = np.linspace(0, X.shape[1], 512, endpoint=False, dtype=int)
        y = Y[:, take].reshape(-1, Y.shape[-1])
        w, e, t = y[:, :3].T
        x = X[:, take].reshape(-1, n, 2)
        allh = []
        allg = []
        for j in range(0, len(x), 192):
            sl = slice(j, j + 192)
            v, c, u = moments(x[sl], d, f)
            g = np.ascontiguousarray(
                np.concatenate([v, c[:, None], u[:, None]], 1)[:, :, 1:]
            )
            allg.append(g @ g.transpose(0, 2, 1))
            allh.append(np.c_[v[:, :, 0], c[:, 0], u[:, 0]])
        H = np.vstack(allg)
        Z = np.vstack(allh)
        assert H.shape == (len(x), 13, 13)
        V = Z[:, :11]

        def cov(a, b):
            a = a / a.sum()
            return (a * (b - a @ b)) @ V

        b0 = cov(w, e)
        for r in targets:
            scale = 32 / r
            K = 5.0e5 / (n * r**2)
            u = np.array([r - 32, np.sqrt(r / 32) - 1])
            delta = Z[:, 11:] @ u
            wr = w * np.exp(2 * (delta - delta.max()))
            G = K * np.einsum("i,ijk->jk", wr / wr.sum(), H)
            en = (
                scale**2 * t
                + scale * (e - t)
                + K * np.einsum("i,rij,j->r", u, H[:, 11:, 11:], u)
            )
            b = cov(wr, en) + G[:11, 11:] @ u
            accum[r].append(
                (
                    G[:11, :11],
                    b - scale**2 * b0,
                    b,
                    delta.std(),
                    wr.mean() ** 2 / (wr**2).mean(),
                    abs(wr / wr.mean()).max(),
                    wr @ en / wr.sum(),
                )
            )
    for r, records in accum.items():
        H, b, g = [np.mean(list(x), axis=0) for x in list(zip(*records))[:3]]
        R = H + ridge * np.diag(np.maximum(1.0e-14, H.diagonal()))
        dw = -rate * np.linalg.solve(R, b)
        result = shifted(f, r, dw)
        info = dict(
            parent=data(keys[0])["fit"],
            train=keys,
            ridge=ridge,
            rate=rate,
            samplesPerTwist=len(y),
            metric=H,
            gradient=b,
            rawGradient=g,
            dw=dw,
            naive=[
                dict(sd=t, ess=q, tail=l, energy=e) for _, _, _, t, q, l, e in records
            ],
            pred=-2 * b @ dw - dw @ H @ dw,
            rawPred=-2 * g @ dw - dw @ H @ dw,
            seconds=time.monotonic() - start,
            peakKiB=resource.getrusage(0).ru_maxrss,
        )
        out(tag + str(r), dict(**result, **info))
        print(tag, r, info["pred"], info["rawPred"], info["seconds"], flush=True)


def test(key):
    d = data(key)
    assert d["valid"]
    f = data(d["fit"])
    assert key not in f["train"]
    s = envelope(d, d["fit"])
    x, y = bank("day/" + key)
    parent = shifted(data(f["parent"]), d["rs"], np.zeros(11))
    p = np.array(parent["params"])
    p[101] = d["tw"]
    t = envelope(d, d["fit"])
    t.p[:] = p
    dw = np.array(parent["w"]) - s.w
    z = []
    for a in x:
        l = State.ev(t, a) - State.ev(s, a)
        z.append(np.c_[l[:, 0], l[:, 2], l[:, 5:]] + s.basis.ev(a, dw))
    result = estimate(y, np.vstack(z), s.K)
    result["saving"] = result.pop("gain") * [-1, 1]
    result["pinSaving"] = result.pop("pin") * [-1, 1]
    result["naiveEnergy"] = result.pop("energy")
    out("law_" + key, result)
    print(key, result["saving"], result["ESS"], result["tail"], flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "solve":
        solve(sys.argv[2], sys.argv[3:])
    elif sys.argv[1] == "test":
        for k in sys.argv[2:]:
            test(k)
    else:
        raise ValueError(sys.argv)
