"""Measure the new comparison only. Never pool it with the earlier joint sample."""

import json
from pathlib import Path
import numpy as np
from analysis30 import splits
from controls import analyze, se
from frozen import terms, digest
from order import time_stats, temporal_contrast, prev, lock
from pilot_parent import pilot
from qrec_verify import stats
from report import summary

seeds = (1006431, 1006432)
blocks = (0, 512, 1024, 1536)
parts = [f"{seed}-{first:04d}" for seed in seeds for first in blocks]
previous = Path(__file__).resolve().parents[1] / "gas-warm/bcc"


def loadbank():
    gate = json.loads(Path("native.json").read_text())
    assert gate["passed"] and gate["trial"] == lock == digest(prev / "joint.npz")
    groups = []
    info = []
    hashes = []
    for seed in seeds:
        a = dict(np.load(f"{seed}-warm.npz"))
        assert (
            int(a["seed"]) == seed
            and str(a["sha"]) == lock
            and str(a["binary"]) == gate["binary"]
        )
        assert a["warm"].shape == (79, 32) and a["widths"].shape == (78, 2)
        bank = []
        for first in blocks:
            d = dict(np.load(f"{seed}-{first:04d}.npz"))
            assert int(d["seed"]) == seed and int(d["first"]) == first
            assert d["rows"].shape == (128, 2, 32, 4) and d["signs"].shape == (128, 32)
            assert d["ql"].shape == (512, 32, 2) and d["accept"].shape == (512, 2)
            np.testing.assert_allclose(
                d["ql"][3::4, :, 1], d["rows"][:, 0, :, 1], atol=1e-7, rtol=0
            )
            hashes.append(str(d["positions"]))
            bank.append(d)
        r, s, q, acc = [
            np.concatenate([x[k] for x in bank])
            for k in ["rows", "signs", "ql", "accept"]
        ]
        assert (abs(s) == 1).all() and np.isfinite(q).all() and np.isfinite(r).all()
        groups.append((r.transpose(1, 0, 2, 3), s, q))
        info.append(
            dict(
                seed=seed,
                tau=float(a["tau"]),
                burn=float(a["burn"]),
                seconds=float(bank[-1]["elapsed"]),
                accept=acc.mean(0).tolist(),
                order_warm=a["warm"].reshape(79, 2, 16).mean(2).tolist(),
            )
        )
    assert len(set(hashes)) == len(parts)
    # Regroup for start-type diagnostics. Both banks contain 16+16 chains.
    idx = np.r_[0:16, 32:48, 16:32, 48:64]
    r, s, q = [
        np.take(np.concatenate(pair, axis=axis), idx, axis=axis)
        for pair, axis in zip(zip(*groups), (2, 1, 1))
    ]
    return r, s, q, info


def controls():
    cal = json.loads(Path("parent-plan.json").read_text())
    old = pilot()
    assert (
        old["inputs"] == cal["inputs"]
        and old["seed"] == cal["seed"]
        and cal["orientation"] == -1
    )
    for a, b in [
        (old["raw"], cal["raw"]),
        (old["scale"], cal["scale"]),
        (old["coefficients"]["hermitian"], cal["coefficients"]["hermitian"]),
    ]:
        np.testing.assert_allclose(a, b, atol=1e-10, rtol=0)
    return cal


def comparison(r, s):
    return splits(
        r, np.stack([np.ones_like(s), s]), ["parent", "joint"], dict(gain=[1, -1]), True
    )


def deletion(r, s, cal):
    p, q = r
    w = np.exp(2 * (q[:, :, 1] - p[:, :, 1]))
    z = s * np.sqrt(w) / cal["scale"] * (q[:, :, 0] - p[:, :, 0])
    d = np.stack([p[:, :, 0], w * q[:, :, 0], w, z]).mean(1)

    def point(a):
        u, v, m, t = a
        delta = u - v / m
        return np.stack([delta, delta - cal["coefficients"]["hermitian"] * t])

    values = []
    for i in range(d.shape[1]):
        a = np.delete(d, i, axis=1)
        mu = point(a.mean(1))
        j = point((a.sum(1, keepdims=True) - a) / (a.shape[1] - 1))
        error = [se(x) for x in j]
        values.append(np.stack([mu, error]))
    return np.array(values).transpose(2, 0, 1)


def diagnostics(r, s, ql, cal):
    series = np.concatenate([r[0], ql[3::4, :, :1]], axis=2)
    ref = summary(series)
    p, q = r
    sig = s * np.exp(q[:, :, 1] - p[:, :, 1]) / cal["scale"]
    a, b = ref["energy"]
    return dict(
        parent=ref,
        parent_z=abs(a + 7696.383) / np.hypot(b, 0.063),
        ratio=dict(**stats.ess(sig.T), **stats.rhat(sig.T)),
        order=dict(**stats.ess(ql[:, :, 0].T), **stats.rhat(ql[:, :, 0].T)),
    )


def run():
    cal = controls()
    r, s, ql, info = loadbank()
    report = comparison(r, s)
    gain = report["all"]["gain"]
    c = analyze(*r, s, cal)
    np.testing.assert_allclose(
        [c["raw"]["value"], c["raw"]["se"]],
        [gain["raw"], gain["se"]],
        atol=1e-9,
        rtol=0,
    )
    _, impact, z = terms(*r, s, -1, cal["scale"])
    adj = impact - z["hermitian"] * cal["coefficients"]["hermitian"]
    robustness = {}
    for name, v, x in zip(
        ("raw", "hermitian"), deletion(r, s, cal), (impact, adj - adj.mean())
    ):
        np.testing.assert_allclose(v[:, 0], c[name]["jack"], atol=1e-9, rtol=0)
        robustness[name] = dict(
            hill={str(k): stats.hill_alpha(x.T, k) for k in [64, 128, 181, 256, 512]},
            min_chain_z=float(np.min(v[:, 0] / v[:, 1])),
            deletions=v.tolist(),
        )
    results = {}
    diag = {}
    slices = {
        "all": slice(None),
        "ordered": slice(32),
        "uniform": slice(32, None),
        "a": np.r_[0:16, 32:48],
        "b": np.r_[16:32, 48:64],
    }
    for key, idx in slices.items():
        u, v, o = np.take(r, np.arange(64)[idx], axis=2), s[:, idx], ql[:, idx]
        diag[key] = diagnostics(u, v, o, cal)
        if key != "all":
            results[key] = analyze(*u, v, cal)
        if key in ["a", "b"]:
            report[key] = comparison(u, v)
    old = json.loads((previous / "long.json").read_text())["controls"]["all"]["raw"]
    delta = gain["raw"] - old["value"]
    err = np.hypot(gain["se"], old["se"])
    threshold = max(0.03, 3 * gain["se"], 3 * gain["influence"]["sigma_blocking"])
    joint = report["all"]["states"]["joint"]
    gauges = diag["all"]
    gates = dict(
        raw=bool(gain["raw"] > threshold),
        starts=bool(
            min(results[k]["raw"]["value"] for k in ["ordered", "uniform", "a", "b"])
            > 0
        ),
        order=bool(gauges["order"]["rhat"] < 1.01),
        ratio=bool(gauges["ratio"]["rhat"] < 1.01),
        parent=bool(gauges["parent_z"] < 3),
        kinetic=bool(
            abs(joint["kinetic_gap"]) < 3 * joint["kinetic_se"]
            and all(
                a["parent"]["kinetic"]["status"] == "pass"
                and a["parent"]["kinetic"]["value"] < 3
                for a in diag.values()
            )
        ),
        direct=all(
            a["parent"]["diagnostics"]["status"] in ("pass", "warn")
            for a in diag.values()
        ),
    )
    elapsed = sum(t["seconds"] for t in info)
    historical = json.loads((prev / "bcc.json").read_text())
    bank = np.load(prev / "sampler.npz")
    # Charge the original bank and every scoring pass, even those for other variants.
    spent = float(bank["seconds"]) + historical["elapsed"]
    return dict(
        banks=info,
        paired=report,
        controls=c,
        groups=results,
        diagnostics=diag,
        order=time_stats(ql[:, :, 0].T),
        ratios=time_stats((s * np.exp(r[1, :, :, 1] - r[0, :, :, 1])).T),
        halves=temporal_contrast(r, False, 2),
        quarters=temporal_contrast(r, False, 4),
        robustness=robustness,
        previous=[old["value"], old["se"]],
        new_minus_previous=[delta, err],
        threshold=threshold,
        gates=gates,
        passed=all(gates.values()),
        seconds=elapsed,
        pilot_seconds=spent,
        efficiency=elapsed / (elapsed + spent) / c["hermitian"]["variance_ratio"],
    )


if __name__ == "__main__":
    d = run()
    print(d["gates"], d["threshold"], d["new_minus_previous"])
    for k, x in d["controls"].items():
        print(k, x["value"], x["se"], x["stats"])
    Path("parent.json").write_text(json.dumps(d, allow_nan=False, indent=2) + "\n")
