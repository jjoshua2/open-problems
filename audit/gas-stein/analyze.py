"""Cross-fit in whole BCC chains. Preserve the original estimate separately."""

import json
import sys
from pathlib import Path

import numpy as np
from frozen import digest
from qrec_verify import stats
from read_energy import BCC, read

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "gas-energy" / "bcc"
RIDGE = 0.001
OFFSET = -7696.0


def fit(m, g, ids):
    # m and g contain per-chain first and uncentered second moments of
    # [E - OFFSET, T_lap - T_grad, 12 pair controls, 10 shell controls].
    beta = {}
    for f in range(4):
        tr = ids[ids % 4 != f]
        assert len(tr) and np.all(tr % 4 != f)
        a = m[tr].mean(0)
        cov = g[tr].mean(0) - np.outer(a, a)
        h = cov[1:, 1:]
        assert (h.diagonal() > 0).all()
        # Equivalent to fitting standardized controls with a fixed ridge.
        beta[f] = np.linalg.solve(h + RIDGE * np.diag(h.diagonal()), cov[1:, 0])
    return np.stack([beta[i] for i in range(4)])


def predict(m, g, ids):
    b = fit(m, g, ids)
    return (m[ids, 0] - (m[ids, 1:] * b[ids % 4]).sum(1)).mean(), b


def record(seed):
    z = read(f"{seed}.json")
    assert z["seed"] == seed and digest(f"{seed}.npy") == z["sha256"]
    fields = np.load(f"{seed}.npy")
    r = original(seed)
    assert fields.shape == (2048, 64, 22) and np.isfinite(fields).all()
    data = np.concatenate(
        [r[:, :, [0]] - OFFSET, r[:, :, [2]] - r[:, :, [3]], fields], -1
    )
    means = data.mean(0)
    g = np.einsum("tij,tik->ijk", data, data) / len(data)
    ids = np.arange(64)
    _, b = predict(means, g, ids)
    correction = -np.einsum("tik,ik->ti", data[:, :, 1:], b[ids % 4])
    np.savez_compressed(
        f"moments-{seed}.npz", means=means, gram=g, correction=correction
    )


def original(seed):
    root = SOURCE / f"measurements-bcc-{seed}"
    h = next(d for d in read(SOURCE / "manifest.json") if int(d["seed"]) == seed)
    blocks = []
    for i in range(0, 4096, 256):
        p = root / f"{seed}-{i:04d}.npz"
        assert digest(p) == h["sha256"][p.name]
        with np.load(p) as a:
            assert int(a["first"]) == i and int(a["seed"]) == seed
            blocks.append(a["rows"])
    return np.concatenate(blocks)


def error(x, deleted=None):
    # Rows are time, columns are independent chains.
    s = stats.sigma_estimates(x.T)
    jack = (
        s["sigma_chain_means"]
        if deleted is None
        else np.std(deleted) * np.sqrt(len(deleted) - 1)
    )
    block = s["sigma_blocking"]
    return {
        "energy": x.mean(),
        "se": max(jack, block),
        "jack": jack,
        "blocking": block,
        "iat": s["sigma_iat"],
        "blocked_out": s["blocking_out_of_levels"],
    }


def diff(a, b):
    val = a["energy"] - b["energy"]
    se = np.hypot(a["se"], b["se"])
    return {"gain": val, "se": se, "z": val / se}


def arm(seed):
    r = original(seed)
    x = r[:, :, 0]
    with np.load(f"moments-{seed}.npz") as data:
        m, g, shift = (data[k] for k in ["means", "gram", "correction"])
    assert m.shape == (64, 24) and g.shape == (64, 24, 24) and shift.shape == x.shape
    np.testing.assert_allclose(m[:, 0], (x - OFFSET).mean(0), rtol=0, atol=1e-10)
    np.testing.assert_allclose(
        m[:, 1], (r[:, :, 2] - r[:, :, 3]).mean(0), rtol=0, atol=1e-10
    )
    ids = np.arange(len(m))
    point, coef = predict(m, g, ids)
    y = x + shift
    np.testing.assert_allclose(y.mean(), point + OFFSET, atol=1e-9, rtol=0)
    np.testing.assert_allclose(
        shift.mean(0), -(coef[ids % 4] * m[:, 1:]).sum(1), rtol=0, atol=1e-9
    )
    w = np.c_[np.ones(len(ids)), -coef[ids % 4]]
    np.testing.assert_allclose(
        ((y - OFFSET) ** 2).mean(0), np.einsum("ij,ijk,ik->i", w, g, w), rtol=1e-9
    )
    drop = np.array([predict(m, g, np.delete(ids, j))[0] for j in ids])
    raw_drop = (m[:, 0].sum() - m[:, 0]) / (len(m) - 1)
    raw = error(x)
    adj = error(y, drop)
    delta = error(shift, drop - raw_drop)
    delta["z"] = delta["energy"] / delta["se"]
    groups = {}
    for name, axis in [("time", 0), ("start", 1)]:
        a, b = [error(v) for v in np.split(y, 2, axis=axis)]
        groups[name] = {"parts": [a, b], "check": diff(a, b)}
    source = read(SOURCE / "report.json")["parent" if seed == BCC[0] else "joint"]
    np.testing.assert_allclose(
        [raw["energy"], raw["se"]], source["estimate"], rtol=0, atol=1e-9
    )
    t = read(f"{seed}.json")
    cost = t["total_seconds"] / (source["seconds"] + source["burn"])
    return {
        "seed": seed,
        "raw": raw,
        "adjusted": adj,
        "shift": delta,
        "groups": groups,
        "coefficients": coef.tolist(),
        "adjusted_range": [y.min(), y.max()],
        "fold_shifts": [shift[:, i::4].mean() for i in range(4)],
        "delete_span": [drop.min() + OFFSET, drop.max() + OFFSET],
        "variance_ratio": adj["se"] ** 2 / raw["se"] ** 2,
        "time_fraction": cost,
        # Descriptive only. Long-block variance can differ from point variance.
        "block_variance_ratio": {
            str(k): np.var(y.T.reshape(-1, k).mean(1))
            / np.var(x.T.reshape(-1, k).mean(1))
            for k in [1, 4, 16, 64, 256, 512, 1024, 2048]
        },
        "tail": {str(k): stats.hill_alpha(y - y.mean(), k) for k in (128, 512, 1024)},
    }


def report():
    a, b = map(arm, BCC)
    raw = diff(a["raw"], b["raw"])
    adj = diff(a["adjusted"], b["adjusted"])
    shift = diff(a["shift"], b["shift"])
    ratio = adj["se"] / raw["se"]
    groups = {}
    for k in ("time", "start"):
        groups[k] = [
            diff(i, j) for i, j in zip(a["groups"][k]["parts"], b["groups"][k]["parts"])
        ]
    checks = [v["check"]["z"] for s in [a, b] for v in s["groups"].values()]
    checks += [
        (i["gain"] - j["gain"]) / np.hypot(i["se"], j["se"]) for i, j in groups.values()
    ]
    return {
        "parent": a,
        "joint": b,
        "raw": raw,
        "adjusted": adj,
        "shift": shift,
        "quote_vs_adjusted": diff({"energy": -7696.383, "se": 0.063}, b["adjusted"]),
        "groups": groups,
        "ratio": ratio,
        "split_z": checks,
        "pursue": bool(ratio <= 0.9 and max(map(abs, checks)) < 3),
    }


if __name__ == "__main__":
    if sys.argv[1:] == ["--record"]:
        for seed in BCC:
            record(seed)
    elif sys.argv[1:]:
        raise SystemExit("usage: analyze.py [--record]")
    data = report()
    print(json.dumps(data, indent=2, allow_nan=False))
