"""Chain jackknife on frozen, odd-chain evaluations. Hermiticity is a diagnostic."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from qrec_verify import stats
from qrec_verify.molecule import kinetic_estimators_gate


def means(a):
    m = a.mean(1)
    return [float(m.mean()), float(m.std(ddof=1) / np.sqrt(len(m)))]


def summary(r):
    e, l, t, g, q = r.transpose(2, 1, 0)
    if not np.isfinite(r).all():
        raise ValueError("non-finite sample")
    diag = stats.diagnose(e, l).to_dict()
    # The 0.1% tail fit needs >=50,000 observations. Leave unavailable
    # statistics null without altering any data or gate.
    for key, value in diag["values"].items():
        if isinstance(value, float) and not np.isfinite(value):
            diag["values"][key] = None
    return {
        "energy": means(e),
        "order": means(q),
        "order_rhat": stats.rhat(q)["rhat"],
        "halves": [means(m) for m in np.split(e, 2, axis=1)],
        "kinetic": kinetic_estimators_gate(t, g),
        "diagnostics": diag,
    }


def parent(r):
    report = {
        "n": int(r["rows"].shape[0] * r["rows"].shape[1]),
        "seed": int(r["seed"]),
        "seconds": float(r["seconds"]),
        "warm": r["warm"].tolist(),
        "tau": float(r["tau"]),
        "acceptance": r["accept"].mean(0).tolist(),
        "combined": summary(r["rows"]),
    }
    for i, k in enumerate(["ordered", "uniform"]):
        report[k] = summary(np.split(r["rows"], 2, axis=1)[i])
    a, b = report["ordered"]["energy"], report["uniform"]["energy"]
    report["start_z"] = abs(a[0] - b[0]) / np.hypot(a[1], b[1])
    return report


def estimate(e, l, y, sign):
    # Shape (states, chains, time). The first state supplies all samples.
    d = l - l[0]
    r = sign * np.exp(d - d.max((1, 2), keepdims=True))
    avg = lambda v: v.mean((1, 2))
    r = r / np.sqrt(avg(r * r))[:, None, None]
    w = r * r
    raw = avg(w * e) - e[0].mean()
    cross = avg(r * (e - e[0]))
    return np.stack([raw, raw - cross, cross, avg(w * y), 1 / avg(w * w), avg(r)], 1)


def paired(*args):
    out = estimate(*args)
    n = args[0].shape[1]
    jacks = np.stack([estimate(*(np.delete(a, i, axis=1) for a in args)) for i in range(n)])
    se = jacks.std(axis=0) * np.sqrt(n - 1)
    return {
        "delta": out.tolist(),
        "se": se.tolist(),
        "vs_refit": (out - out[1]).tolist(),
        "vs_refit_se": ((jacks - jacks[:, 1:2]).std(axis=0) * np.sqrt(n - 1)).tolist(),
        "max_delete_shift": np.abs(jacks - out).max(0).tolist(),
    }


def run(source):
    r = np.load(source + ".npz", allow_pickle=False)
    report = parent(r)
    for k in ["ordered", "uniform", "combined"]:
        print(
            k,
            report[k]["energy"],
            report[k]["kinetic"]["value"],
            report[k]["order"],
            [g["name"] for g in report[k]["diagnostics"]["gates"] if g["status"] != "pass"],
            flush=True,
        )
    Path("parent.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if source not in ("series", "fit") or not Path("test-control.npz").exists():
        return
    assert r["rows"].shape == (192, 64, 5)
    p = r["rows"][:, 1::2, :4]
    names = ["control", "order", "fourth"]
    z = [np.load("test-" + k + ".npz") for k in names]
    assert len({str(a["bank"]) for a in z}) == 1
    expected = (
        str(r["test_sha256"])
        if "test_sha256" in r
        else hashlib.sha256(r["x"][:, 1::2].tobytes()).hexdigest()
    )
    if expected != str(z[0]["bank"]):
        raise ValueError("Test positions differ from the parent sample")
    e, l, t, g = np.stack([p] + [a["rows"] for a in z]).transpose(3, 0, 2, 1)
    sign = np.stack([np.ones_like(e[0])] + [a["phase"].T for a in z])
    assert np.isfinite([e, l, t, g]).all() and (abs(sign) == 1).all()
    result = {
        "states": ["parent"] + names,
        "columns": ["raw", "adjusted", "cross", "kinetic_gap", "weight_fraction", "overlap"],
        "bank": str(z[0]["bank"]),
        "seconds": [float(a["seconds"]) for a in z],
        "flips": (sign < 0).sum((1, 2)).tolist(),
        "max_log_difference": abs(l - l[0]).max((1, 2)).tolist(),
        "test_parent": means(e[0]),
        "all": paired(e, l, t - g, sign),
    }
    for k, idx in [("ordered", slice(0, 16)), ("uniform", slice(16, 32))]:
        result[k] = paired(e[:, idx], l[:, idx], (t - g)[:, idx], sign[:, idx])
    # Leave directions and hyperparameters fixed. Every test position counts.
    for i, k in enumerate(names, 1):
        print(
            k, "estimates", result["all"]["delta"][i], "se", result["all"]["se"][i], flush=True
        )
    Path("paired.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run(sys.argv[1])
