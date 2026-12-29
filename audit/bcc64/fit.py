"""One regularized response step per arm. Never use the odd chains for fitting."""

import json
import time
from pathlib import Path

import numpy as np
from bank import Engine, I, P
from engine import complete, switched
from train import squeeze


def expand(x):
    """Embed the same function in a joint tangent space, all new coefficients zero."""
    p = complete(P)
    base = Engine(I, p, "double")
    u = {**p, **switched(p, 1, 0.0)}
    mid = Engine(I, u, "double").order(u, x)[0]
    u["mid"] = np.stack([np.round(mid, 10), np.full(3, 0.1)], 1)
    v = {
        **p,
        "top": np.concatenate([p["top"], p["top"][-1:]]),
        "mid": np.concatenate([p["mid"], p["mid"][-1:]]),
    }
    for k in "fm":
        v[k] = np.concatenate([p[k], np.zeros_like(p[k][:1])])
    for k in "uHVWeEBCALJNOxXYhqD":
        v[k + "3"] = np.zeros_like(p[k + "2"])
    new = Engine(I, v, "double")
    v["h3"] = new.means(v, x)[0][3, : p["e0"].size].round(10)
    both = {
        **v,
        **{k: u[k] for k in ["span", "D0", "D1", "D2"]},
        "mid": np.concatenate([u["mid"], v["mid"][-1:]]),
    }
    models = {"control": p, "order": u, "fourth": v}
    trial = Engine(I, both, "double")
    y = x[:8]
    e0, l0, s0, *_ = base.energy(p, y)
    for w in [*models.values(), both]:
        E = Engine(I, w, "double")
        e, l, s, *_ = E.energy(w, y)
        np.testing.assert_allclose(e, e0, atol=1e-11, rtol=0)
        np.testing.assert_allclose(l, l0, atol=1e-9, rtol=0)
        np.testing.assert_array_equal(s, s0)
    return trial, both, models


def choose(O, B, F, cost, chains):
    """Compare four shrinkages by chain folds. The endpoint test uses untouched chains."""

    def moments(z):
        a = O[z] - O[z].mean(0)
        f = F[z] - F[z].mean()
        return -a.T @ f / len(f), B[z].T @ B[z] / len(f)

    def fit(g, H, r):
        sc = np.sqrt(np.maximum(H.diagonal(), 1e-16))
        M = (H + cost) / sc / sc[:, None]
        M[np.diag_indices_from(M)] += r * len(g) / 100
        d = np.linalg.solve(M, g / sc) / sc
        # Limit the log-amplitude shift. Curvature only forecasts a local step.
        z = O @ d
        return d * min(
            0.75, 0.085 / max(z.std(), 1e-15), 0.6 / max(abs(z - z.mean()).max(), 1e-15)
        )

    ridges = [0.02, 0.2, 2.0, 20.0]
    cv = []
    for k in range(4):
        train = chains % 4 != k
        g, H = moments(train)
        gg, HH = moments(~train)
        cv.append([float(2 * gg @ d - d @ HH @ d) for d in [fit(g, H, r) for r in ridges]])
    i = np.argmax(np.mean(cv, axis=0))
    g, H = moments(np.ones(len(F), bool))
    step = fit(g, H, ridges[i])
    return step, {
        "n": len(step),
        "ridge": ridges[i],
        "ridges": ridges,
        "fold_forecasts": cv,
        "rms": float((O @ step).std()),
        "forecast": float(2 * g @ step - step @ H @ step),
    }


def run():
    t = time.monotonic()
    r = np.load("fit.npz")
    assert r["seed"] == 8064201 and r["rows"].shape == (192, 64, 5)
    x = r["x"][:, ::2].reshape(-1, 192)
    F = r["rows"][:, ::2, 0].ravel()
    chains = np.tile(np.arange(32), 192)
    E, p, models = expand(x[:512])
    # Fit-only winsorization. Never clip test energies.
    m = np.median(F)
    w = 10 * np.median(abs(F - m))
    train = np.clip(F, m - w, m + w)

    def deriv(z):
        return np.concatenate(
            [E.run(p, q, 2)[3] for q in np.array_split(z, max(1, len(z) // 256))]
        )

    O = deriv(x)
    print("derivatives", O.shape, time.monotonic() - t, flush=True)
    # A short proposal samples the quadratic energy cost, as in train/gain.py.
    y, _, ac = Engine(I, P, "double").sample(P, x, float(r["tau"]) / 10, 1, 8064237)
    B = (deriv(y) - O) * np.sqrt(1e6 / (2 * 64 * np.mean((y - x) ** 2)))
    rng = np.random.default_rng(8064238)
    j = rng.choice(len(x), 256, replace=False)
    V = deriv(squeeze(E, x[j], rng.uniform(0.2, 0.8, len(j)))) - O[j]
    stats = {"fit_rows": len(x), "fit_clipped": int((train != F).sum()), "accept": ac, "arms": {}}
    groups = {
        "control": [k + str(i) for i in range(3) for k in "eEBCAL"],
        "order": ["D0", "D1", "D2"],
        "fourth": [k + "3" for k in "uHVWeEBCAL"],
    }
    for name, keys in groups.items():
        ix = np.concatenate([np.arange(E.size)[E.where[k]] for k in keys])
        v = V[:, ix]
        d, h = choose(O[:, ix], B[:, ix], train, 5 * v.T @ v / len(v), chains)
        z = np.zeros(E.size)
        z[ix] = d
        q = E.unflat(E.flat(p) + z, p)
        params = {**models[name], **{k: q[k] for k in keys}}
        # Directional finite difference in the actual, separately packaged arm.
        A = Engine(I, params, "double")
        delta = A.flat(params) - A.flat(models[name])

        def perturb(alpha, A=A, name=name, delta=delta):
            tmp = A.unflat(A.flat(models[name]) + alpha * delta, models[name])
            return A.run(tmp, x[:48])[0]

        diff = (perturb(1e-4) - perturb(-1e-4)) / 2e-4
        gap = float(np.max(abs(diff - O[:48] @ z)))
        assert gap < 1e-6, gap
        h.update(derivative_error=gap, keys=keys)
        stats["arms"][name] = h
        print(name, h, flush=True)
        np.savez_compressed(name + ".npz", **params)
    stats["seconds"] = time.monotonic() - t
    Path("training.json").write_text(json.dumps(stats, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
