"""Fixed reverse test. Column zero is the directly sampled robust state."""

import json
from pathlib import Path

import numpy as np
from analysis30 import splits
from energy_report import difference, peak, primary, validate_pair
from energy_tails import run as tail_report
from frozen import base, digest, terms
from long_report import summarize
from qrec_verify import stats
from qrec_verify.molecule import kinetic_estimators_gate
from read_energy import REVERSE, event, layout, liquid, read


def contrast(rows):
    # The gain is always parent minus robust. Here only the parent needs weights.
    signs = rows[..., 2] * rows[0, :, :, 2]
    reduced = rows[:, :, :, [0, 1, 3, 4]]
    c = splits(reduced, signs, ["robust", "parent"], {"gain": [-1, 1]}, False)
    own = rows[0]
    diag = stats.diagnose(own[:, :, 0].T, own[:, :, 1].T).to_dict()
    for k, v in diag["values"].items():
        if isinstance(v, float) and not np.isfinite(v):
            diag["values"][k] = None
    kin = kinetic_estimators_gate(own[:, :, 3].T, own[:, :, 4].T)
    r, p = reduced
    gain = c["all"]["gain"]
    parent = c["all"]["states"]["parent"]
    val, inf, _ = terms(r, p, signs[1], 1, 1.0)
    np.testing.assert_allclose(val, gain["raw"], atol=2e-9, rtol=0)
    span = validate_pair(gain, *rows, -1)
    w = np.exp(2 * (p[:, :, 1] - r[:, :, 1]))
    infl_parent = w / w.mean() * (p[:, :, 0] - parent["energy"])
    sg = stats.sigma_estimates(infl_parent.T)
    se = max(gain["se"], gain["influence"]["sigma_blocking"])
    sd = primary(own[:, :, 0])
    return (
        {
            "contrasts": c,
            "diagnostics": diag,
            "kinetic": kin,
            "trial": sd,
            "parent": [parent["energy"], max(parent["se"], sg["sigma_blocking"])],
            "parent_sigma": sg,
            "gain": [gain["raw"], se],
            "deletion_span": span,
        },
        inf,
        infl_parent,
    )


def report():
    rows, fields, d, info = liquid(REVERSE)
    _, order = layout(REVERSE)
    assert rows.shape == (2, 512, 32, 5) and fields.shape == (2048, 32, 4)
    assert len(set(h for v in info for h in v["hashes"])) == 64
    cal = read(base.parent / "gas-warm/fcc/fcc-plan.json")
    assert cal["input"] == digest(base / "fcc/fresh.npz")
    # Invert both the order of the logs and the old pilot normalization.
    inv = (
        fields[..., 1]
        * fields[..., 3]
        * np.exp(fields[..., 2] - fields[..., 0])
        * cal["scale"]
    )
    main, u, v = contrast(rows)
    x = rows[0, :, :, 0]
    diagnostics = {
        k: summarize(y)
        for k, y in {
            "inverse_ratio": inv,
            "log_trial": fields[..., 0],
            "spin": d,
            "log_parent": fields[..., 2],
        }.items()
    }
    parts = {}
    for name, indices in {
        "high": np.arange(16),
        "low": np.arange(16, 32),
        "first": np.flatnonzero(order < 16),
        "second": np.flatnonzero(order >= 16),
    }.items():
        s, _, _ = contrast(np.take(rows, indices, axis=2))
        parts[name] = {**s, "indices": indices.tolist()}
    for a, b in [("high", "low"), ("first", "second")]:
        assert sorted(parts[a]["indices"] + parts[b]["indices"]) == list(range(32))
        np.testing.assert_allclose(
            (parts[a]["trial"][0] + parts[b]["trial"][0]) / 2,
            x.mean(),
            rtol=0,
            atol=1e-9,
        )
    checks = {
        k: difference(parts["high"][k], parts["low"][k])
        for k in ("trial", "parent", "gain")
    }
    lower = max(0.03, 3 * main["gain"][1])
    p = main["contrasts"]["all"]["states"]["parent"]
    gates = {}
    for k in ("inverse_ratio", "log_trial", "spin"):
        y = diagnostics[k]
        gates[k] = max(q["rhat"] for q in [y["full"], *y["halves"]]) < 1.01
        gates[k + "_start"] = abs(y["start"]["z"]) < 3
    gates.update(
        opposed=all(i["opposed"] for i in info),
        launch=(fields[:, :, 0] >= -200).all(),
        primary=main["gain"][0] > lower,
        splits=all(s["gain"][0] > 0 for s in parts.values()),
        deletions=main["deletion_span"][0] > 0,
        energy_balance=all(abs(y["z"]) < 3 for y in checks.values()),
        trial_kinetic=main["kinetic"]["value"] < 3,
        parent_kinetic=abs(p["kinetic_gap"]) < 3 * p["kinetic_se"],
        diagnostics=main["diagnostics"]["status"] in ("pass", "warn"),
    )
    ex = {
        k: event(REVERSE, peak(y))
        for k, y in {"trial": x - x.mean(), "gain": u, "parent": v}.items()
    }
    return {
        "arms": info,
        "summary": main,
        "mixing": diagnostics,
        "parts": parts,
        "threshold": lower,
        "extremes": ex,
        "balance": checks,
        "sign_changes": int((inv < 0).sum()),
        "chain_order": order.tolist(),
        "trial_vs_465": difference([-22654.98, 0.63], main["trial"]),
        "trial_vs_listed": difference([-22439.0, 0.7], main["trial"]),
        "gates": gates,
        "passed_before_x64": all(gates.values()),
    }


def save(name, obj):
    Path(name).write_text(
        json.dumps(obj, indent=2, allow_nan=False, default=lambda x: x.item()) + "\n"
    )


if __name__ == "__main__":
    obj = report()
    tails = tail_report(REVERSE, -1)
    np.testing.assert_allclose(
        tails["main"]["gain"], obj["summary"]["gain"][0], rtol=0, atol=2e-9
    )
    save("report.json", obj)
    save("tails.json", tails)
