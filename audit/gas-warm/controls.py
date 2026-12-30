"""Independent-pilot additive controls. Keep the ordinary ratio estimate intact."""

import json
from pathlib import Path
import numpy as np
from frozen import calibrate, terms, base
from sensitivity import check


def plan(family):
    frozen = json.loads(Path(family + "-plan.json").read_text())
    actual = calibrate(family)
    assert actual["input"] == frozen["input"]
    for key in (
        "scale",
        "energy_center",
        "influence_p95",
        "energy_p95",
        "raw",
        "orientation",
    ):
        np.testing.assert_allclose(actual[key], frozen[key], rtol=1e-12, atol=1e-10)
    assert frozen["coefficients"].keys() == actual["coefficients"].keys()
    for k, a in actual["coefficients"].items():
        np.testing.assert_allclose(a, frozen["coefficients"][k], rtol=1e-10, atol=1e-10)
    return frozen


def se(j):
    return float(np.std(j) * np.sqrt(len(j) - 1))


def analyze(p, q, s, cal):
    # Steps by chains. Controls use signed ratios with an external fixed scale,
    # including inside jackknife replicates. Only the ordinary ratio re-normalizes.
    def evaluate(a, b, u):
        raw, impact, z = terms(a, b, u, cal["orientation"], cal["scale"])
        return raw, impact, {k: -z[k] * beta for k, beta in cal["coefficients"].items()}

    raw, impact, shifts = evaluate(p, q, s)
    j = []
    adj = {k: [] for k in shifts}
    for i in range(len(s[0])):
        point, _, r = evaluate(*(np.delete(t, i, axis=1) for t in (p, q, s)))
        j.append(point)
        for k, x in r.items():
            adj[k].append(point + x.mean())
    j = np.asarray(j)
    out = {"raw": dict(value=raw, se=se(j), jack=j.tolist(), stats=check(impact.T))}
    for k, shift in shifts.items():
        u = np.array(adj[k])
        boot = np.random.default_rng(1363041).integers(len(j), size=(5000, len(j)))
        baseline = np.var(j[boot], axis=1)
        ok = baseline > 0
        ratio = np.var(u[boot], axis=1)[ok] / baseline[ok]
        out[k] = dict(
            value=raw + shift.mean(),
            se=se(u),
            shift=shift.mean(),
            shift_se=se(u - j),
            jack=u.tolist(),
            stats=check((impact + shift - shift.mean()).T),
            variance_ratio=se(u) ** 2 / se(j) ** 2,
            ratio_interval=np.quantile(ratio, [0.025, 0.975]).tolist(),
        )
    return out


def two_arm(a, b):
    # Each arm observation bank is grouped by its 24 common initial configurations.
    out = {}
    for k in a:
        ja, jb = np.array(a[k]["jack"]), np.array(b[k]["jack"])
        out[k] = dict(
            difference=b[k]["value"] - a[k]["value"],
            difference_se=se(jb - ja),
            shared_mean=(b[k]["value"] + a[k]["value"]) / 2,
            shared_se=se((ja + jb) / 2),
        )
    return out


def efficiency(family, seconds, result):
    if family == "bcc":
        pilot_seconds = float(np.load(base / "bcc/pilot.npz")["seconds"])
    else:
        a = np.load(base / "fcc/fresh.npz")
        pilot_seconds = float(a["sampling"] + a["seconds"][:2].sum())
    return dict(
        seconds=seconds,
        pilot_seconds=pilot_seconds,
        efficiency={
            k: seconds / (seconds + pilot_seconds) / x["variance_ratio"]
            for k, x in result.items()
            if k != "raw"
        },
    )
