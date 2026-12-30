"""Independent validation of the mixed launch under production sampling."""

import json
from pathlib import Path
import numpy as np
from qrec_verify import stats
from controls import plan, efficiency
from report_warm import arm, rates
from absolute import apply, fit
from frozen import base, digest


def run():
    d = dict(np.load("production.npz"))
    assert int(d["seed"]) == 1363051
    assert str(d["sha"]) == digest(base / "fcc/robust.npz")
    assert (
        str(d["binary"]) == json.loads((base / "fcc/probe.json").read_text())["binary"]
    )
    assert d["fields"].shape == (2, 64, 32, 2) and d["rows"].shape == (2, 32, 32, 5)
    np.testing.assert_equal(
        d["widths"][1:], np.load(base / "fcc/fresh.npz")["warm"][:, 0]
    )
    np.testing.assert_allclose(
        d["fields"][:, 1::2], d["rows"][:, :, :, [1, 2]], atol=1e-7, rtol=0
    )
    assert np.isfinite(d["fields"]).all() and (abs(d["fields"][:, :, :, 1]) == 1).all()
    assert np.isfinite(d["rows"]).all() and np.isfinite(d["warm"]).all()
    np.testing.assert_allclose(
        d["fields"][0, 0, :, 0], d["warm"][-1], atol=1e-7, rtol=0
    )
    cal = plan("fcc")
    report, impact = arm(d["rows"], cal)
    p, q = d["fields"]
    ratio = p[:, :, 1] * q[:, :, 1] * np.exp(q[:, :, 0] - p[:, :, 0]) / cal["scale"]
    arms = d["rows"]
    direct = json.loads(Path("direct-plan.json").read_text())
    assert direct["input"] == cal["input"]
    for k, v in fit("fcc")["coefficients"].items():
        np.testing.assert_allclose(v, direct["coefficients"][k], rtol=1e-10)
    absolute = apply(
        *arms[:, :, :, [0, 1, 3, 4]], arms[0, :, :, 2] * arms[1, :, :, 2], direct
    )
    low = (d["warm"][[20, 22]] < -200).sum(1)
    rh = stats.rhat(ratio.T)["rhat"]
    g = report["controls"]["raw"]
    v = g["stats"]
    # Report the raw checks individually. A Hill warning cannot certify finite variance.
    gates = dict(
        launch=bool(low.sum() == 0),
        ratio=bool(rh < 1.01),
        diagnostics=report["passed"],
        tail=bool(v["hill_sqrt_n"] >= 3),
        gain=bool(g["value"] > max(0.5, 3 * g["se"], 3 * v["sigma_blocking"])),
    )
    return dict(
        report=report,
        direct=absolute,
        low=low.tolist(),
        low_by_cycle=(p[:, :, 0] < -200).sum(1).tolist(),
        ratio_rhat=rh,
        ratio_ess=stats.ess(ratio.T),
        ratio_rhat_first32=stats.rhat(ratio[:32].T)["rhat"],
        influence=rates(abs(impact) > cal["influence_p95"]),
        energy=rates(abs(arms[0, :, :, 0] - cal["energy_center"]) > cal["energy_p95"]),
        time=d["seconds"].tolist(),
        launch_seconds=float(d["launch"]),
        acceptance=d["accept"].mean(0).tolist(),
        timings=efficiency("fcc", float(d["seconds"].sum()), report["controls"]),
        direct_timing=efficiency("fcc", float(d["seconds"].sum()), absolute),
        checks=gates,
    )


if __name__ == "__main__":
    out = run()
    print(out["checks"], out["ratio_rhat"], out["report"]["parent"])
    Path("production.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
