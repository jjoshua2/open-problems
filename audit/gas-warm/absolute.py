"""Secondary test on the direct mean itself. No reweighting of the energy."""

from pathlib import Path
import json
import sys
import numpy as np
from frozen import pilot, terms, calibrate
from controls import two_arm, plan, se, efficiency
from sensitivity import check


def features(p, q, s, scale):
    return dict(
        kinetic=p[:, :, 2] - p[:, :, 3],
        hermitian=terms(p, q, s, 1, scale)[2]["hermitian"],
    )


def fit(family):
    p, q, s, sha, _ = pilot(family)
    scale = calibrate(family)["scale"]
    z = features(p, q, s, scale)
    # Regress chain means to include autocorrelation. No centering in production.
    a = p[:, :, 0].mean(0)
    beta = {
        key: float(np.cov(a, x.mean(0), ddof=0)[0, 1] / x.mean(0).var())
        for key, x in z.items()
    }
    return dict(input=sha, scale=scale, coefficients=beta)


def apply(p, q, s, cal):
    z = features(p, q, s, cal["scale"])
    a = p[:, :, 0]

    def series(x):
        chain = x.mean(0)
        j = (chain.sum() - chain) / (len(chain) - 1)
        return dict(value=x.mean(), se=se(j), jack=j.tolist(), stats=check(x.T))

    raw = series(a)
    out = {"raw": raw}
    for k, beta in cal["coefficients"].items():
        y = -beta * z[k]
        u = series(a + y)
        u.update(
            shift=y.mean(),
            shift_se=se(np.array(u["jack"]) - raw["jack"]),
            variance_ratio=(u["se"] / raw["se"]) ** 2,
        )
        out[k] = u
    return out


def run(family):
    frozen = json.loads(Path("direct-plan.json").read_text())
    actual = fit(family)
    assert frozen["input"] == plan(family)["input"] == actual["input"]
    np.testing.assert_allclose(frozen["scale"], actual["scale"], rtol=1e-12)
    for k, x in actual["coefficients"].items():
        np.testing.assert_allclose(frozen["coefficients"][k], x, atol=1e-10, rtol=1e-10)
    if family == "fcc":
        data = dict(np.load("paired.npz"))
        assert int(data["seed"]) == 1363021
        out = {}
        for label, rows in zip(
            ["short", "long"], data["rows"].transpose(1, 0, 2, 3, 4)
        ):
            out[label] = apply(
                *rows[:, :, :, [0, 1, 3, 4]],
                rows[0, :, :, 2] * rows[1, :, :, 2],
                frozen,
            )
        both = out["paired_starts"] = two_arm(out["short"], out["long"])
        cost = {
            k: dict(variance_ratio=(v["shared_se"] / both["raw"]["shared_se"]) ** 2)
            for k, v in both.items()
            if k != "raw"
        }
        secs = float(data["sampling"] + data["score_seconds"].sum())
    else:
        from order import current

        p, s, *_ = current("long")
        out = {
            label: apply(*p[:, :, idx], s[:, idx], frozen)
            for label, idx in [
                ("all", slice(None)),
                ("ordered", slice(16)),
                ("uniform", slice(16, None)),
            ]
        }
        cost = out["all"]
        secs = float(np.load("pilot.npz")["seconds"])
    out["costs"] = efficiency(family, secs, cost)
    return out


if __name__ == "__main__":
    family = sys.argv[1]
    assert family in ("fcc", "bcc")
    prepare = "--fit" in sys.argv
    target = Path("direct-plan.json" if prepare else "absolute.json")
    d = fit(family) if prepare else run(family)
    print(d if prepare else d["costs"])
    target.write_text(json.dumps(d, allow_nan=False, indent=2) + "\n")
