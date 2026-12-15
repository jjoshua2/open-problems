# SPDX-License-Identifier: Apache-2.0
"""Refit existing charge and spin Fourier coefficients of two box states."""
from itertools import product
from pathlib import Path
import json
import sys

import numpy as np
from fit_modes import BASES, OUT, SPLITS, digest
from modes import DEN, N

SHELLS = (1, 2, 4, 5, 8, 9, 10, 13)
TEST = {310052: (771211, 771212), 685120: (771215, 771216)}
ARMS = {"q5": [3], "charge": list(range(8)), "spin": list(range(8, 16)), "both": list(range(16))}


def operators(x, g):
    x = x.reshape(-1, N, 2)
    h = np.array([(i, j) for i, j in product(range(-4, 5), repeat=2)
                  if (i > 0 or (i == 0 and j > 0)) and i*i+j*j in SHELLS])
    k = 2*np.pi*h
    phase = np.exp(1j*(x@k.T))/np.sqrt(N)
    masks = ((h*h).sum(-1)[:, None] == np.array(SHELLS)).astype(float)
    fs, ds, ls = [], [], []
    for z in (phase, phase*np.repeat([1., -1.], N//2)[None, :, None]):
        rho = z.sum(1)
        power = abs(rho)**2-1
        fs.append(power@masks)
        ls.append(-2*power@((k*k).sum(1)[:, None]*masks))
        im = -2*(z*rho.conj()[:, None, :]).imag
        ds.append(np.stack([im@(k[:, j, None]*masks) for j in range(2)],
                           axis=2).reshape(len(x), 2*N, -1))
    f = np.concatenate(fs, -1)
    d = np.concatenate(ds, -1).transpose(0, 2, 1)
    l = np.concatenate(ls, -1)
    return f, -(l+2*np.einsum("bij,bj->bi", d, g))/DEN, (d@d.transpose(0, 2, 1))/DEN


def reduce(seed):
    path = OUT/f"samples_{seed}.npz"
    with np.load(path) as z:
        base = int(z["base"])
        assert seed == int(z["seed"]) and seed in SPLITS[base]+TEST[base]
        assert str(z["sha256"]) == BASES[base]
        f, a, k = map(np.concatenate, zip(*(operators(u, v)
                                          for u, v in zip(z["positions"], z["gradient"]))))
        assert all(np.isfinite(arr).all() for arr in (f, a, k, z["energy"]))
        np.savez(OUT/f"lowtmp_{seed}.npz", e=z["energy"], f=f, a=a, k=k,
                 sha=digest(path), rates=z["rates"].mean(0))


def analyze(base, fit_only=False):
    info = dict(train=SPLITS[base], test=TEST[base], base_sha256=BASES[base], models={}, samples={})
    assert set(info["train"]).isdisjoint(info["test"])
    path = Path(f"grouped-results/box_{base}.npz")
    assert digest(path) == BASES[base]
    state = dict(np.load(path))

    def read(seed):
        with np.load(OUT/f"lowtmp_{seed}.npz") as z:
            info["samples"][seed] = dict(sha256=str(z["sha"]), rates=z["rates"].tolist())
            return z["e"], z["f"], z["a"], z["k"]

    train = [read(s) for s in SPLITS[base]]
    e = np.concatenate([t[0].ravel() for t in train])
    f = np.concatenate([t[1] for t in train])
    z = f-f.mean(0)
    cov = z.T@z/len(z)
    force = z.T@(e-e.mean())/len(z)
    h = np.mean([t[3].mean(0) for t in train], axis=0)+3e-5*cov+1e-5*np.diag(cov.diagonal())
    info["standardized_gradient"] = (2e6*force/z.std(0)).tolist()
    for name, idx in ARMS.items():
        d = np.zeros(16)
        d[idx] = -np.linalg.solve(h[np.ix_(idx, idx)], force[idx])
        d *= min(1., .1/max(np.sqrt(d@cov@d), 1e-14))
        p = state["p"].copy()
        p[:16] += d/N  # the original state uses unnormalized densities
        dst = OUT/f"low_{name}_{base}.npz"
        np.savez(dst, **{**state, "p": p})
        info["models"][name] = dict(d=d.tolist(), sd=float(np.sqrt(d@cov@d)), sha256=digest(dst))
    if fit_only:
        (OUT/f"lowtrain_{base}.json").write_text(json.dumps(info, indent=2)+"\n")
        return
    for seed in TEST[base]:
        e, f, a, k = read(seed)
        data = dict(base=e)
        for name, model in info["models"].items():
            d = np.asarray(model["d"])
            q = np.einsum("i,bij,j->b", d, k, d)
            data[name] = np.stack([2*f@d, a@d-q, q], axis=1).reshape(*e.shape, 3)
        dst = OUT/f"lowtest_{seed}.npz"
        np.savez_compressed(dst, **data)
        info["samples"][seed]["test_sha256"] = digest(dst)
    (OUT/f"lowfit_{base}.json").write_text(json.dumps(info, indent=2)+"\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["--fit-only"]:
        for b in SPLITS:
            analyze(b, fit_only=True)
    elif len(sys.argv) > 1:
        reduce(int(sys.argv[1]))
    else:
        for b in SPLITS:
            analyze(b)
