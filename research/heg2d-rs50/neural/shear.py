# SPDX-License-Identifier: Apache-2.0
"""Exploratory derivatives under small coordinate changes of the whole state."""
import json
from itertools import product

import numpy as np

from modes import A, B, C, N, Q
from fit_modes import OUT, SPLITS, digest

LABELS = ("pair_long", "pair_trans", "side_long", "side_trans")


def fields(x):
    """Return four D4-equivariant vector fields in fractional coordinates."""
    x = x.reshape(-1, N, 2)
    result = np.zeros((len(x), 4, N, 2))
    for swap, sign in product((False, True), (-1, 1)):
        r = np.eye(2)[::-1 if swap else 1]*[1, sign]
        q = Q@r
        polarizations = np.array([Q, [-Q[1], Q[0]]])@r/np.linalg.norm(q)
        h = np.exp(2j*np.pi*(x@q))
        pair = (h*h.mean(1, keepdims=True).conj()).imag
        result[:, :2] += pair[:, None, :, None]*polarizations[:, None, :]
        for g in (A@r, B@r, C@r):
            z = np.exp(2j*np.pi*(x@g))
            amp = z.mean(1)
            # Opposite Bragg vectors have opposite displacement response.
            side = (h*z).mean(1)*amp.conj()-(h*z.conj()).mean(1)*amp
            wave = (h.conj()*side[:, None]).imag
            weight = (polarizations@g)/np.linalg.norm(g)
            result[:, 2:] += wave[:, None, :, None]*(weight[:, None]*polarizations)[:, None, :]
    return (result-result.mean(2, keepdims=True))/4


def check():
    x = np.random.default_rng(6571).random((3, N, 2))
    t = fields(x)
    for r in (np.eye(2)[::-1], np.diag([1, -1])):
        np.testing.assert_allclose(fields(x@r), t@r, atol=1e-13)
    np.testing.assert_allclose(fields((x+.27)%1), t, atol=1e-13)
    np.testing.assert_allclose(fields(x[:, ::-1]), t[:, :, ::-1], atol=1e-13)
    np.testing.assert_allclose(t.sum(2), 0, atol=1e-13)


def derivative(e, o):
    # One independent chain per row. Jackknife the standardized slope.
    def slope(a, b):
        return 2*np.mean((a-a.mean())*(b-b.mean()))/b.std()
    g = slope(e, o)
    loo = np.array([slope(np.delete(e, i, 0), np.delete(o, i, 0)) for i in range(len(e))])
    return dict(slope=g, jackknife_sem=loo.std()*np.sqrt(len(e)-1),
                max_chain_shift=max(abs(loo-g)), sd_log=o.std())


def main():
    check()
    report = {}
    for base, seeds in SPLITS.items():
        fit = json.loads((OUT/f"fit_{base}.json").read_text())
        energies, scores = [], []
        for seed in seeds:
            path = OUT/f"samples_{seed}.npz"
            assert digest(path) == fit["samples"][str(seed)]["sha256"]
            with np.load(path) as z:
                g = z["gradient"].reshape(-1, N, 2)
                x = z["positions"].reshape(-1, N, 2)
                o = np.concatenate([np.einsum("bind,bnd->bi", fields(u), v)
                                    for u, v in zip(np.split(x, 24), np.split(g, 24))])
                energies.append(z["energy"]*1e6)
                scores.append(o.reshape(24, 400, 4))
        e, o = np.concatenate(energies), np.concatenate(scores)
        report[base] = {}
        for name, ix in (("first", slice(48)), ("second", slice(48, None)), ("all", slice(None))):
            report[base][name] = {label: derivative(e[ix], o[ix, :, i])
                                  for i, label in enumerate(LABELS)}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
