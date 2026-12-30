"""Fit all BCC arms on the old transfer bank only. No test-set input."""

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from engine import Engine, complete
from fit import choose
from states30 import AMP, MOVE, here, load
from train import squeeze


def run(src):
    start = time.monotonic()
    I, m = load(100)
    old = complete(m["parent"])
    p = m["zero"]
    r = dict(np.load(src, allow_pickle=False))
    bdir = here / "bcc"
    assert int(r["seed"]) == 1006401 and r["rows"].shape == (256, 48, 5)
    for i in range(0, 256, 32):
        with np.load(bdir / f"factor100-{i:03}.npz") as a:
            assert hashlib.sha256(r["x"][i : i + 32].tobytes()).hexdigest() == str(
                a["positions"]
            )
            np.testing.assert_array_equal(a["rows"][:, 0], r["rows"][i : i + 32, :, :4])
    x = r["x"].reshape(-1, 192)
    F = r["rows"][:, :, 0].ravel()
    E = Engine(I, p, "double")
    p = {**p, "h3": E.means(p, x[:512])[0][3, : p["e0"].size].round(10)}
    E = Engine(I, p, "double")
    base = Engine(I, old, "double")
    for v, w, tol in zip(
        E.energy(p, x[:8]), base.energy(old, x[:8]), [1e-11, 1e-8, 0, 1e-6, 1e-6], strict=True
    ):
        np.testing.assert_allclose(v, w, atol=tol, rtol=0)
    idx = np.tile(np.arange(48), 256)
    med = np.median(F)
    width = 10 * np.median(abs(F - med))
    target = np.clip(F, med - width, med + width)
    groups = {
        "joint": [k + "3" for k in AMP + MOVE],
        "matched": [k + "2" for k in AMP + MOVE],
        "motion": [k + "3" for k in MOVE],
    }
    names = groups["joint"] + groups["matched"]
    cols = {k: np.arange(E.size)[E.where[k]] for k in names}
    allcols = np.concatenate(list(cols.values()))

    def deriv(x):
        return np.concatenate(
            [E.run(p, z, 2)[3][:, allcols] for z in np.array_split(x, max(1, len(x) // 192))]
        )

    O = deriv(x)
    print("training derivatives", O.shape, time.monotonic() - start, flush=True)
    y, _, ac = base.sample(old, x, float(r["tau"]) / 10, 1, 1006437)
    B = (deriv(y) - O) * np.sqrt(1e6 / (128 * np.mean((y - x) ** 2)))
    rng = np.random.default_rng(1006438)
    j = rng.choice(len(x), 256, replace=False)
    V = deriv(squeeze(E, x[j], rng.uniform(0.2, 0.8, len(j)))) - O[j]
    out = dict(
        seed=int(r["seed"]), n=len(x), clipped=int((F != target).sum()), accept=ac, arms={}
    )
    for k, keys in groups.items():
        hit = np.concatenate([cols[name] for name in keys])
        sub = np.array([np.where(allcols == i)[0].item() for i in hit])
        v = V[:, sub]
        d, h = choose(O[:, sub], B[:, sub], target, 5 * v.T @ v / len(v), idx)
        z = np.zeros(E.size)
        z[hit] = d
        q = E.unflat(E.flat(p) + z, p)
        before = old if k == "matched" else p
        new = {**before, **{name: q[name] for name in keys}}
        A = Engine(I, new, "double")
        delta = A.flat(new) - A.flat(before)

        def perturb(alpha):
            u = A.unflat(A.flat(before) + alpha * delta, before)
            return A.run(u, x[:48])[0]

        gap = float(abs((perturb(1e-4) - perturb(-1e-4)) / 2e-4 - O[:48, sub] @ d).max())
        assert gap < 1e-6, gap
        log, sg, *_ = A.run(new, x)
        bm, bs, *_ = base.run(old, x)
        assert np.isfinite(log).all() and (abs(sg) == 1).all()
        r1 = bs * sg * np.exp(log - bm)
        weights = r1**2 / (r1 @ r1)
        h.update(
            keys=keys,
            derivative_error=gap,
            flips=int((r1 < 0).sum()),
            weight_count=float(1 / (weights @ weights)),
            signed_overlap=float(r1.mean() / np.sqrt((r1 * r1).mean())),
            max_share=float(weights.max()),
        )
        np.savez_compressed(k + ".npz", **new)
        h["sha256"] = hashlib.sha256(Path(k + ".npz").read_bytes()).hexdigest()
        out["arms"][k] = h
        print(k, h["forecast"], gap, h["weight_count"], time.monotonic() - start, flush=True)
    out["elapsed"] = time.monotonic() - start
    Path("train100.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run(sys.argv[1])
