"""BCC long trajectories. Test the raw outcome before considering any adjustment."""

from pathlib import Path
import json
import numpy as np
from controls import analyze, plan, efficiency
from order import current, full


def run():
    cal = plan("bcc")
    r, s, q, l, _ = current("long")
    assert s.shape == (512, 32) and (abs(s) == 1).all()
    out = full("long")
    report = out["paired"]
    controls = {}
    for label, idx in [
        ("all", slice(None)),
        ("ordered", slice(16)),
        ("uniform", slice(16, None)),
    ]:
        u = analyze(r[0, :, idx], r[1, :, idx], s[:, idx], cal)
        a = report[label]["gain"]
        np.testing.assert_allclose(
            [u["raw"]["value"], u["raw"]["se"]], [a["raw"], a["se"]], rtol=0, atol=1e-9
        )
        controls[label] = u
    out["controls"] = controls
    out["costs"] = efficiency("bcc", out["time"][1], controls["all"])
    a = report["all"]["gain"]
    par = report["all"]["states"]["parent"]
    out["gates"] = dict(
        raw_gain=bool(
            a["raw"] > max(0.03, 3 * a["se"], 3 * a["influence"]["sigma_blocking"])
        ),
        positive_starts=bool(
            min(report[k]["gain"]["raw"] for k in ["ordered", "uniform"]) > 0
        ),
        starts=bool(
            max(abs(out[k]["start_z"]) for k in ["energy", "order"]) < 3
            and abs(out["start_gain_z"]) < 3
        ),
        order=bool(out["order"]["rhat"] < 1.01),
        parent=bool(out["parent_z"] < 3),
        reweighted_kinetic=bool(abs(par["kinetic_gap"]) < 3 * par["kinetic_se"]),
        diagnostics=all(
            v["diagnostics"]["status"] in ("pass", "warn")
            and v["kinetic"]["status"] == "pass"
            for v in out["diagnostics"].values()
        ),
    )
    out["lead"] = all(out["gates"].values())
    return out


if __name__ == "__main__":
    v = run()
    print(v["gates"], v["lead"])
    for k, u in v["controls"]["all"].items():
        print(k, u["value"], u["se"], u["stats"]["sigma_blocking"])
    Path("long.json").write_text(json.dumps(v, indent=2, allow_nan=False) + "\n")
