"""Independent, bounded finite differences for real signed amplitudes. Diagnostic only."""
import numpy as np


def signed_rows(result, count):
    logabs, sign = map(np.asarray, result[:2])
    if (logabs.shape != (count,) or logabs.dtype != np.float64 or
            not np.isfinite(logabs).all() or sign.shape != (count,) or
            sign.dtype.kind not in "if" or not np.all(np.isin(sign, [-1, 1]))):
        raise ValueError("expected finite FP64 log magnitudes and real signs ±1")
    return logabs, sign


def laplacian_kinetic(x, evaluate, h, *, batch=256, center=None):
    """-Δψ/(2ψ) at x. evaluate(rows) returns log|ψ|, sign in the given order."""
    x = np.asarray(x)
    if (x.ndim != 2 or not x.size or x.dtype != np.float64 or not np.isfinite(x).all()
            or not np.isfinite(h) or h <= 0 or type(batch) is not int or batch < 2):
        raise ValueError("invalid configurations, step or displacement batch")
    n, d = x.shape
    log0, sign0 = signed_rows(evaluate(x) if center is None else center, n)
    step = batch // 2
    out = np.zeros(n)
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        for lo in range(0, n*d, step):
            row, col = np.divmod(np.arange(lo, min(n*d, lo+step)), d)
            shifted = np.repeat(x[row], 2, axis=0)
            idx = np.arange(0, len(shifted), 2)
            shifted[idx, col] += h
            shifted[idx+1, col] -= h
            if np.any(shifted[idx, col] == x[row, col]) or np.any(shifted[idx+1, col] == x[row, col]):
                raise ValueError("unrepresentable displacement")
            log, sign = signed_rows(evaluate(shifted), len(shifted))
            ratio_minus_one = np.expm1(log.reshape(-1, 2) - log0[row, None])
            crossed = sign.reshape(-1, 2) != sign0[row, None]
            ratio_minus_one[crossed] = -2 - ratio_minus_one[crossed]
            np.add.at(out, row, ratio_minus_one.sum(axis=1))
        out /= -2*h*h
    if not np.isfinite(out).all():
        raise ValueError("invalid kinetic energy")
    return out
