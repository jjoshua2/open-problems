# SPDX-License-Identifier: Apache-2.0
"""O-09: shared helpers. Runs from HEG2D-response directory conventions via sys.path."""
import sys, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
RESP = HERE.parent / 'HEG2D-response'
sys.path.insert(0, str(RESP))
import os
os.chdir(RESP)
from draw import rescale, L
from build_neural import local, expand, reduce
import nodebase as nb
from equations import evaluate, stats, weights
from response import spectral, solve
from report import blocks, se, rhat

def contrasts(ms):
    def difference(c):
        e, z, j = [sum(v * m[i] for v, m in zip(c, ms)) for i in (0, 1, 2)]
        return [e, max(blocks(z), (len(j) - 1) * se(j))]
    return dict(map=difference([1, -1, 0, 0]), amplitude=difference([1, 0, -1, 0]),
                both=difference([1, 0, 0, -1]), interaction=difference([-1, 1, 1, -1]),
                ess=[m[3] for m in ms], peak_chain=[m[5] for m in ms])

def corners(half, full, part=lambda x: x):
    """size.py convention: E(d,b) with corners (1/2,1/2),(1,1/2),(1/2,1),(1,1); amplitude a=spectral."""
    def unscale(R, d):
        l, e, f, m, K = R
        return l, e, f / d, m / d, K / d ** 2
    h, f = unscale(half, .5), unscale(full, 1.)
    rows = [(h, .5), (f, .5), (h, 1.), (f, 1.)]
    return [evaluate(tuple(part(q) for q in R), b * spectral) for R, b in rows]

def save(file, d):
    Path(file).write_text(json.dumps(d, indent=1, allow_nan=False, default=lambda x: x.tolist()) + '\n')

def positions(rs):
    y = np.load(f'draws/n{rs}.npz')['y']
    return y, np.ascontiguousarray(y[:, :, :52].reshape(-1, 26, 2))

def shell_features(x):
    """Per-shell charge and spin structure sums sum_k (|rho_k|^2 - N), shape (n, 8) each."""
    n = len(x)
    Fc = np.zeros((n, 8)); Fs = np.zeros((n, 8))
    sg = np.r_[np.ones(13), -np.ones(13)]
    for k in range(len(nb.G)):
        ph = x @ nb.G[k]
        c, s = np.cos(ph), np.sin(ph)
        Fc[:, nb.SH[k]] += c.sum(1) ** 2 + s.sum(1) ** 2 - 26
        Fs[:, nb.SH[k]] += (c * sg).sum(1) ** 2 + (s * sg).sum(1) ** 2 - 26
    return Fc, Fs
