"""Recompute the FCC control, uncertainty and all paired estimates using complete chains."""

import json
from pathlib import Path
import numpy as np
from analysis30 import splits
from bounded import digest, limits
from qrec_verify import stats
from qrec_verify.molecule import kinetic_estimators_gate
from report import means
from robust import fit_data, archive


def sensitivity(parent, trial):
    # An exact identity on these rows, not an alternative scoring method.
    a, b = parent[:, :, 0], trial[:, :, 0]
    w = np.exp(2 * (trial[:, :, 1] - parent[:, :, 1]))
    w /= w.mean()
    local = a - b
    redistribution = (1 - w) * (b - b.mean())
    influence = w * (b - (b * w).mean()) - (a - a.mean())
    j = int(np.argmax(abs(influence)))

    def gain(exclude):
        mask = ~exclude
        return float(a[mask].mean() - (w * b)[mask].sum() / w[mask].sum())

    step, chain = np.indices(w.shape)
    return dict(
        local_mean=local.mean(),
        weight_term=redistribution.mean(),
        row=j,
        step=int(step.flat[j]),
        chain=int(chain.flat[j]),
        parent_energy=a.flat[j],
        weight_multiple=w.flat[j],
        local_contribution=local.flat[j] / a.size,
        weight_contribution=redistribution.flat[j] / a.size,
        drop_row=gain(np.arange(a.size).reshape(a.shape) == j),
        drop_chain=[gain(chain == i) for i in range(a.shape[1])],
    )


def full():
    v = dict(np.load("fresh.npz"))
    data = json.loads(Path("models.json").read_text())
    check = json.loads(Path("numerics.json").read_text())
    old = json.loads((archive / "check-refit.json").read_text())
    assert check["positions_sha256"] == old["positions_sha256"]
    fit = fit_data()
    names = v["names"].tolist()
    assert names == ["parent", "robust", "ordinary"]
    for k, h in zip(names[1:], v["hashes"], strict=True):
        m = data["arms"][k]
        assert digest(k + ".npz") == m["sha"] == str(h)
        np.testing.assert_allclose(
            fit["arms"][k]["delta"], m["delta"], atol=1e-10, rtol=1e-8
        )
        assert (
            m["safe"] and m["condition"]["safe"] and fit["arms"][k]["gate"] == m["gate"]
        )
        assert (
            np.shape(check["errors"][k]) == (3, 6)
            and (np.abs(check["errors"][k]) < limits).all()
        )
    previous = np.load(archive / "reverse.npz")
    assert int(v["seed"]) == 1363011 and str(v["positions"]) != str(
        previous["positions"]
    )
    rows = v["rows"]
    large = data["arms"]["robust"]["gate"]
    assert rows.shape == (3, 96 if large else 32, 32 if large else 16, 5)
    assert np.isfinite(rows).all() and (np.abs(rows[:, :, :, 2]) == 1).all()
    sg = rows[:, :, :, 2] * rows[0, :, :, 2]
    out = splits(
        rows[:, :, :, [0, 1, 3, 4]],
        sg,
        names,
        dict(robust=[1, -1, 0], ordinary=[1, 0, -1], robust_over_ordinary=[0, -1, 1]),
        False,
    )
    e, l, _, t, g = rows[0].transpose(2, 1, 0)
    diag = stats.diagnose(e, l).to_dict()
    for key, value in diag["values"].items():
        if isinstance(value, float) and not np.isfinite(value):
            diag["values"][key] = None
    kin = kinetic_estimators_gate(t, g)
    mu, se = means(e)
    z = abs(mu + 22654.98) / np.hypot(se, 0.63)
    assert np.isfinite(v["condition"]).all()
    out["control"] = dict(
        energy=[mu, se],
        z=z,
        diagnostics=diag,
        kinetic=kin,
        passed=bool(
            z < 3 and kin["status"] == "pass" and diag["status"] in ("pass", "warn")
        ),
    )
    out["sampling"] = dict(
        seed=int(v["seed"]),
        accept=v["accept"].mean(0).tolist(),
        seconds=float(v["sampling"]),
        scoring_seconds=v["seconds"].tolist(),
        max_condition=v["condition"].max(axis=(1, 2)).tolist(),
    )
    out["sensitivity"] = {}
    for k, y in zip(names[1:], rows[1:], strict=True):
        detail = sensitivity(rows[0], y)
        np.testing.assert_allclose(
            detail["local_mean"] + detail["weight_term"],
            out["all"][k]["raw"],
            rtol=0,
            atol=1e-9,
        )
        out["sensitivity"][k] = detail
    gain = out["all"]["robust"]
    trial = out["all"]["states"]["robust"]
    out["effect_threshold"] = bool(gain["raw"] > max(0.5, 3 * gain["se"]))
    out["large_bank"] = large
    out["direction_correlation"] = float(
        np.corrcoef(
            np.stack([a["delta"] for a in fit["arms"].values()])
            @ np.load("response.npz")["O"].reshape(-1, 12).T
        )[0, 1]
    )
    out["reweighted_kinetic_z"] = abs(trial["kinetic_gap"]) / trial["kinetic_se"]
    return out


if __name__ == "__main__":
    d = full()
    print(
        "control",
        d["control"]["passed"],
        d["control"]["energy"],
        d["control"]["diagnostics"]["status"],
    )
    for k in ["robust", "ordinary", "robust_over_ordinary"]:
        u = d["all"][k]
        print(k, u["raw"], u["se"], u["influence"]["hill_sqrt_n"])
    Path("results.json").write_text(json.dumps(d, allow_nan=False, indent=2) + "\n")
