# SPDX-License-Identifier: Apache-2.0
"""Fit only on the first two seeds of each split and archive paired test series."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from modes import P, POWER, operators

OUT = Path("mode-results")
BASES = {
    310052: "d725c188e651d8e9fa9e26b52ceb5fc0590d873f4d2d471e104f9011e49b6c6a",
    685120: "3ad6a6cd01850578923ddaedd6cfd7c9a8fc3b5796fa25d90ddd271566a149ba",
}
# First two seeds fit, final two measure. No validation-dependent tuning.
SPLITS = {310052: (771201, 771202, 771203, 771204),
          685120: (771205, 771206, 771207, 771208)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reduce(seed):
    src = OUT/f"samples_{seed}.npz"
    with np.load(src, allow_pickle=False) as z:
        base = int(z["base"])
        assert seed == int(z["seed"]) and seed in SPLITS[base] and str(z["sha256"]) == BASES[base]
        e, x, g = z["energy"], z["positions"], z["gradient"]
        assert e.shape == (24, 400) and x.shape == g.shape == (*e.shape, 52)
        chunks = [operators(u, v) for u, v in zip(np.split(x.reshape(-1, 52), 75),
                                                 np.split(g.reshape(-1, 52), 75))]
        f, a, k = map(np.concatenate, zip(*chunks))
        assert all(np.isfinite(y).all() for y in (e, f, a, k))
        np.savez(OUT/f"tmp_{seed}.npz", e=e, f=f, a=a, k=k, rates=z["rates"], sha=digest(src))


def fit(e, f, k, n):
    z = f[:, :n]-f[:, :n].mean(0)
    cov = z.T@z/len(z)
    force = z.T@(e-e.mean())/len(z)
    h = k[:n, :n]+3e-5*cov+1e-5*np.diag(cov.diagonal())
    d = -np.linalg.solve(h, force)
    d *= min(1., .1/max(np.sqrt(d@cov@d), 1e-14))
    return dict(d=np.pad(d, (0, P-n)).tolist(), sd=float(np.sqrt(d@cov@d)),
                gradient=(2*force).tolist())


def analyze(base, seeds):
    src = Path(f"grouped-results/box_{base}.npz")
    assert digest(src) == BASES[base]
    info = dict(base_sha256=BASES[base], train=seeds[:2], test=seeds[2:], samples={})

    def arrays(seed):
        with np.load(OUT/f"tmp_{seed}.npz") as z:
            info["samples"][seed] = dict(sha256=str(z["sha"]), rates=z["rates"].mean(0).tolist())
            return z["e"], z["f"], z["a"], z["k"]

    train = [arrays(seed) for seed in seeds[:2]]
    e = np.concatenate([t[0].ravel() for t in train])
    f = np.concatenate([t[1] for t in train])
    k = np.mean([t[3].mean(0) for t in train], axis=0)
    models = {name: fit(e, f, k, n) for name, n in (("power", len(POWER)), ("full", P))}
    info["models"] = models
    for name, model in models.items():
        with np.load(src) as state:
            np.savez(OUT/f"{name}_{base}.npz", **state, modes=model["d"])
        model["sha256"] = digest(OUT/f"{name}_{base}.npz")
    for seed in seeds[2:]:
        e, f, a, k = arrays(seed)
        data = dict(base=e)
        for name, model in models.items():
            d = np.asarray(model["d"])
            q = np.einsum("i,bij,j->b", d, k, d)
            data[name] = np.stack([2*f@d, a@d-q, q], axis=1).reshape(*e.shape, 3)
        dest = OUT/f"test_{seed}.npz"
        np.savez_compressed(dest, **data)
        info["samples"][seed]["test_sha256"] = digest(dest)
    (OUT/f"fit_{base}.json").write_text(json.dumps(info, indent=2)+"\n")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        reduce(int(sys.argv[1]))
    else:
        for b, seeds in SPLITS.items():
            analyze(b, seeds)
