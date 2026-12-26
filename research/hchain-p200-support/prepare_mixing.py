"""Native-endian data for mixing.cpp, including independent log|psi| checks."""

import argparse
import math
from pathlib import Path

import numpy as np


def prepare(folder, path):
    with np.load(folder / "support_check.npz") as data:
        dn, up = np.split(data["x"], 2, axis=1)
        log_p = data["logpsi"].real
    for bits in [dn, up]:
        assert bits.shape == (3072, 102) and bits.dtype == np.int8
        assert np.isin(bits, [0, 1]).all() and (bits.sum(axis=1) == 51).all()
    assert log_p.shape == (3072,) and np.isfinite(log_p[:512]).all()
    singles = (dn + up) == 1
    m = singles.sum(axis=1) // 2
    k = (singles & (singles.cumsum(axis=1) % 2 == 1) & (dn == 1)).sum(axis=1)
    q = (dn + up - 1).cumsum(axis=1)
    raw = 0.125 * (q * q).sum(axis=1)
    fac = np.array([math.lgamma(i + 1) for i in range(52)])
    log_b = (-250 * math.log(2) - fac[m] + fac[k] + fac[m - k]
             - raw / (1 + raw / 128))
    log_abs = 0.5 * np.logaddexp(2 * log_p, 2 * log_b)
    assert np.isfinite(log_abs).all()
    with np.load(folder / "amplitudes.npz") as data:
        lookup, values = data["lookup"], data["values"]
    assert lookup.shape == (102, 9, 9, 4, 3) and lookup.dtype == np.int32
    assert values.shape == (5208100,) and values.dtype == np.float64
    off, rows, cols = lookup.reshape(-1, 3).T
    assert (lookup >= 0).all() and rows.max() <= 62 and cols.max() <= 62
    assert (off.astype(np.int64) + rows * cols <= values.size).all()
    with open(path, "wb") as out:
        lookup.tofile(out)
        values.tofile(out)
        (2 * dn + up).astype(np.int32).tofile(out)
        log_abs.astype(np.float64).tofile(out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    prepare(args.folder, args.path)
