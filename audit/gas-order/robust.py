"""Robust chain-gradient and matched mean-gradient updates of the 12 FCC lifts."""

import json
from pathlib import Path
import numpy as np
from bounded import digest, metrics, old

archive = old.parents[1] / "gas-refit/fcc"


def curvature(b):
    # Center the tangent directions along the parent before projecting H - E.
    x, h = b["P"][:, 1:], b["H"][:, 1:]
    e = b["energy"]
    np.testing.assert_allclose(b["H"] @ np.r_[1, b["q"]], e, atol=1e-11, rtol=0)
    scale = x.std(0)
    assert scale.min() > 1e-12
    y = (h - e[:, None] * x.mean(0)) / scale
    x = (x - x.mean(0)) / scale
    g = x.T @ (y - x * e.mean()) * (1e6 / 136) / len(x)
    eig, V = np.linalg.eigh(g + g.T)
    # No descent extrapolation from negative sample curvature.
    K = (V * np.maximum(eig, 0)) @ V.T
    return scale, K, eig


def huber(G):
    # Norms in the same metric used to solve the quadratic problem.
    z = np.median(G, axis=0)
    cutoff = max(1e-12, 1.5 * np.median(np.linalg.norm(G - z, axis=1)))
    for _ in range(300):
        weights = np.minimum(
            1, cutoff / np.maximum(1e-14, np.linalg.norm(G - z, axis=1))
        )
        nxt = np.average(G, axis=0, weights=weights)
        if np.linalg.norm(nxt - z) < 1e-11 * (1 + np.linalg.norm(nxt)):
            return nxt, weights
        z = nxt
    raise ValueError("Huber location did not converge")


def fit_data():
    b = dict(np.load(old / "basis.npz"))
    v = dict(np.load(archive / "reverse.npz"))
    a = dict(np.load("response.npz"))
    assert str(a["positions"]) == str(v["positions"]) and int(a["seed"]) == 1363003
    assert str(v["sha"]) == digest(archive / "refit.npz")
    meta = json.loads((archive / "bounded.json").read_text())
    assert meta["source"] == digest(old / "basis.npz")
    x = a["O"].transpose(1, 0, 2)
    assert x.shape == (24, 64, 12) and np.isfinite(x).all()
    s, K, eig = curvature(b)
    A = K + 20 * np.eye(12)
    L = np.linalg.cholesky(A)
    e = v["rows"][1, :, :, 0].T
    dl = (v["rows"][1, :, :, 1] - v["rows"][0, :, :, 1]).T
    w = np.exp(2 * (dl - dl.max()))
    base = b["P"][:, 1:] / s
    X = x / s

    def gradient(ids):
        # Reweight the old candidate sample to the parent using only these chains.
        u = w[ids] / w[ids].mean()
        m = (e[ids] * u).mean()
        o = (X[ids] * u[:, :, None]).mean((0, 1))
        return 2 * ((u * (e[ids] - m))[:, :, None] * (X[ids] - o)).mean(1)

    def update(ids, robust):
        g = gradient(ids)
        if robust:
            z, weights = huber(np.linalg.solve(L, g.T).T)
            step = -np.linalg.solve(L.T, z)
        else:
            weights = np.ones(len(ids))
            step = -np.linalg.solve(A, g.mean(0))
        # Truncate along this ray only. No access to held-out derivative rows.
        move = np.r_[base @ step, (X[ids] @ step).ravel()]
        shrink = min(
            1.0,
            0.199 / max(abs(move).max(), 1e-14),
            0.0299
            / max(
                np.mean(move[: len(base)] ** 2) ** 0.5,
                np.mean(move[len(base) :] ** 2) ** 0.5,
                1e-14,
            ),
        )
        return step * shrink, weights, shrink

    ids = np.arange(len(X))
    out = dict(curvature=eig.tolist(), arms={})
    for name in ("robust", "ordinary"):
        robust = name == "robust"
        d, h, r = update(ids, robust)
        changes = base @ d
        cos = []
        for i in ids:
            loo = base @ update(ids[ids != i], robust)[0]
            cos.append(
                float((changes @ loo) / (np.linalg.norm(changes) * np.linalg.norm(loo)))
            )
        held = []
        for fold in range(4):
            test = ids % 4 == fold
            u = update(ids[~test], robust)[0]
            held.append(float(-gradient(ids[test]).mean(0) @ u - 0.5 * u @ K @ u))
        m = metrics(1 + changes)
        tr = metrics(1 + (X @ d).ravel())
        out["arms"][name] = dict(
            delta=(d / s).tolist(),
            weights=h.tolist(),
            shrink=float(r),
            cv=held,
            forecast=float(np.mean(held)),
            loo_cos=cos,
            fit=m,
            response=tr,
            safe=bool(m["passes"] and tr["passes"]),
            gate=bool(
                m["passes"]
                and tr["passes"]
                and min(cos) > 0
                and np.mean(held) > 0.5
                and sum(q > 0 for q in held) >= 3
            ),
        )
    return out


if __name__ == "__main__":
    data = fit_data()
    Path("fit.json").write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
    for k, a in data["arms"].items():
        print(
            k,
            "forecast",
            a["forecast"],
            a["cv"],
            "min loo",
            min(a["loo_cos"]),
            "safe",
            a["safe"],
            "large",
            a["gate"],
        )
