"""Replay the frozen rs 50 decision. Columns 0:16 high D, 16:32 low D."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from qrec_verify import stats
from qrec_verify.molecule import kinetic_estimators_gate

SEEDS = tuple(range(274501, 274505))
BASES = {"settled": (-14444.50, 0.63), "plain": (-14435.65, 0.17)}
ROOT = Path(__file__).resolve().parent


def digest(x):
    return hashlib.sha256(x).hexdigest()


def stat(d):
    assert d.ndim == 1
    s = d.std(ddof=1) / np.sqrt(len(d))
    return {"value": d.mean(), "se": s}


def difference(a, b):
    out = a["value"] - b["value"]
    se = np.hypot(a["se"], b["se"])
    return {"delta": out, "se": se, "z": out / se}


def describe(a):
    # Shared time points use a paired comparison by chain. Separate starts
    # use the spread of independent chain means within each group.
    assert a.shape[1] == 32 and a.shape[0] % 2 == 0
    hi, lo = map(lambda x: stat(x.mean(0)), np.split(a, 2, 1))
    x, y = np.split(a, 2)
    time = stat((x - y).mean(0))
    return {
        "mean": stat(a.mean(0)),
        "high": hi,
        "low": lo,
        "groups": difference(hi, lo),
        "early": stat(x.mean(0)),
        "late": stat(y.mean(0)),
        "time": {**time, "z": time["value"] / time["se"]},
        "rhat": stats.rhat(a.T),
        "ess": stats.ess(a.T),
        "banks": stat(a.reshape(len(a), 2, 4, 4).mean((0, 1, 3))),
    }


def read(seed, coords):
    bank = Path(f"banks/refit-{seed}") if coords else ROOT
    with np.load(bank / f"{seed}.npz", allow_pickle=False) as src:
        z = dict(src)
    assert int(z["seed"]) == seed
    assert (
        z["rows"].shape == (32, 8, 5)
        and z["accept"].shape == (96, 4)
        and z["d"].shape == (97, 8)
    )
    for k in ["rows", "accept", "parity", "d", "d0"]:
        assert np.isfinite(z[k]).all()
    assert np.all(np.abs(z["rows"][:, :, 2]) == 1)
    assert z["parity"].shape == (3,) and np.max(z["parity"]) < 1e-6
    assert np.ptp(z["accept"][64:, 3]) == 0 and (z["accept"][:, 3] > 0).all()
    assert ((z["accept"][:, :3] >= 0) & (z["accept"][:, :3] <= 1)).all()
    assert min(z["d0"][:4]) > max(z["d0"][4:])
    if coords:
        x = np.load(bank / f"{seed}-positions.npy")
        assert x.shape == (32, 8, 822) and digest(x.tobytes()) == str(z["coords_hash"])
        assert digest((bank / "fcc_274_P_137_137_50.npz").read_bytes()) == str(
            z["model"]
        )
    return z


def pool(arrays):
    a = np.concatenate(arrays, axis=1)
    indices = np.arange(32).reshape(4, 2, 4).transpose(1, 0, 2).reshape(-1)
    return a[:, indices], indices


def report(coords):
    banks = [read(s, coords) for s in SEEDS]
    assert len({str(z["model"]) for z in banks}) == 1
    assert len({str(z["coords_hash"]) for z in banks}) == 4
    rows, idx = pool([z["rows"] for z in banks])
    d, _ = pool([z["d"] for z in banks])
    e, l, sign, t, g = rows.transpose(2, 0, 1)
    warm, prod = d[45:65], d[65:]
    assert warm.shape == (20, 32) and prod.shape == (32, 32)
    w, spin, energy = map(describe, [warm, prod, e])
    diag = stats.diagnose(e.T, l.T).to_dict()
    for k, v in diag["values"].items():
        if isinstance(v, float) and not np.isfinite(v):
            diag["values"][k] = None
    sig = stats.sigma_estimates(e.T)
    estimate = {
        "value": e.mean(),
        "se": max(energy["mean"]["se"], sig["sigma_blocking"]),
    }
    ratios = {
        k: difference({"value": x, "se": sd}, estimate) for k, (x, sd) in BASES.items()
    }
    kinetic = kinetic_estimators_gate(t.T, g.T)
    gates = {
        "D_burn": abs(w["groups"]["z"]) < 3,
        "D_production": abs(spin["groups"]["z"]) < 3,
        "D_time": abs(spin["time"]["z"]) < 3,
        "energy": abs(energy["groups"]["z"]) < 3,
        "energy_time": abs(energy["time"]["z"]) < 3,
        "both_groups": max(energy[k]["value"] for k in ("low", "high"))
        < min(x for x, s in BASES.values()),
        "effect": all(v["z"] > 3 for v in ratios.values()),
        "kinetic": kinetic["value"] < 3,
        "diagnostics": diag["status"] in ("pass", "warn"),
    }
    i, j = np.unravel_index(np.abs(e - e.mean()).argmax(), e.shape)
    event = {
        "seed": SEEDS[idx[j] // 8],
        "time": int(i),
        "chain": int(idx[j] % 8),
        "row": rows[i, j].tolist(),
    }
    meta = [
        {
            "seed": int(z["seed"]),
            "model": str(z["model"]),
            "binary": str(z["binary"]),
            "seconds": float(z["seconds"]),
            "parity": z["parity"].tolist(),
            "first": int(z["first"]),
            "second": int(z["second"]),
            "D_set": z["d0"].tolist(),
            "accept": z["accept"][64:].mean(0).tolist(),
            "coord_sha": str(z["coords_hash"]),
        }
        for z in banks
    ]
    return {
        "arms": meta,
        "D_warm": w,
        "D": spin,
        "energy": energy,
        "diagnostics": diag,
        "kinetic": kinetic,
        "sigmas": sig,
        "estimate": estimate,
        "comparisons": ratios,
        "extreme": event,
        "gates": gates,
        "passed_screen": all(gates.values()),
    }


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--coords"])
    print(
        json.dumps(
            report(len(sys.argv) > 1),
            indent=2,
            allow_nan=False,
            default=lambda t: t.item(),
        )
    )
