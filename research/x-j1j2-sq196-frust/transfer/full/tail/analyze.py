"""Recompute the registered comparisons from per-site traces. No sampling.

Run from transfer/full with the analysis verifier on PYTHONPATH.
"""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from qrec_verify import research as R, stats as S
from qrec_verify.spin_stability import assess, verify_trace
from qrec_verify.spin_watch import _tails

PIN = "dc15781097e4064f267f1f139cef1135e576586b"
SEEDS = dict(ordinary=319628073, guided=319628107)

if not __debug__:
    raise RuntimeError("Run the audit with assertions enabled.")


def read(path):
    return json.loads(Path(path).read_text())


def window(y):
    t = _tails(y.reshape(1, -1))[0]
    a = S.tails(y)
    return dict(samples=y.size, mean=float(y.mean()), sigma=float(S.sigma_estimates(y)["sigma"]),
                sqrt=a["alpha_sqrt_n"], pct1=t["hill_pct1"], pct0p1=a["alpha_0p1pct"],
                largest_share=float(((y - y.mean())**2).max() / ((y - y.mean())**2).sum()))


def distance(a, b):
    return (a["energy_per_site"] - b["energy_per_site"]) / math.hypot(
        a["sigma_per_site"], b["sigma_per_site"])


def analyze(arm):
    guided = arm == "guided"
    d = Path("tail", arm)
    card, diag = read(d / "score.json"), read(d / "report.json")
    meta = card["research"]
    inst = read("../instances/Heisenberg/shuriken_96_P.json")
    prev = read("guided/96/second.json")
    assert card["state_hash"] == prev["state_hash"]
    for key in ("instance_sha256", "state_file_sha256", "checkpoint_sha256"):
        assert meta[key] == prev["research"][key]
    assert meta["instance_sha256"] == R.fingerprint(inst)
    assert meta["checkpoint_sha256"] == R.file_digest("96/state.dat")
    assert meta["verifier_commit"] == PIN and meta["spin_compact"]
    assert meta["spin_chains"] == 64 and card["variant"] == "second"
    assert card["seed"] == SEEDS[arm] and diag["mode"] == "observe"
    assert not card["full_budget"] and card["evidence"] == "screen"
    assert card["n_burn"] == (4112 if guided else 4096) == diag["burn"][-1]["sweeps"]
    assert card["stop"] == "budget" and diag["stop"] == "target"
    assert not diag["early_abort"] and diag["status"] == "finished" and not diag["aborted"]
    assert card["n_samples"] == card["budget_samples"] == 262144
    assert card["repeat_check"]["pass"] and card["repeat_check"]["n"] > 0
    assert len(card["kernel_checks"]) == len(diag["blocks"]) == 256
    assert all(k["pass"] and k["control_check"]["pass"] for k in card["kernel_checks"])
    if guided:
        assert meta["spin_guide_sha256"] == R.file_digest("../checks/c-shuriken_96-70219-weights.npz")
        assert R.valid_guide_report(inst, card, meta)
        assert card["guided_burn"] == diag["guided_burn"]
    else:
        assert "guided_burn" not in card and "spin_guide_sha256" not in meta
    z = verify_trace(d / "report.json", card)
    y = z["energy"]
    assert y.shape == (64, 4096)
    assert z["x"].shape == (512, 96) and (z["x"].sum(axis=1) == 0).all()
    full = window(y)
    vals = card["values"]
    assert math.isclose(min(full["sqrt"], full["pct0p1"]), vals["alpha"], rel_tol=1e-10)
    assert math.isclose(full["largest_share"], vals["largest_draw_variance_share"], rel_tol=1e-10)
    cells = np.split(y, 4, axis=1)
    out = {name: card[name] for name in ("energy_per_site", "sigma_per_site", "status",
                                          "seed", "wall_s", "spin_advisories")}
    out.update(burn_s=diag["burn"][-1]["elapsed_s"], bulk_ess=vals["ess_bulk"], tail_ess=vals["ess_tail"],
               bulk_ess_per_second=vals["ess_bulk"] / card["wall_s"],
               max_rhat=max(vals["e_rhat"], vals["logabs_rhat"]), full=full,
               vs_preregistered_pair=distance(card, read("guided/96/summary.json")),
               stability=assess(y), windows=[window(w) for w in cells],
               gate_notes=[g for g in card["gates"] if g["status"] != "pass"],
               kernel_checks=sum(k["n"] for k in card["kernel_checks"]),
               repeat_checks=card["repeat_check"]["n"], trace_sha256=diag["trace"]["sha256"])
    return out


if __name__ == "__main__":
    arms = sys.argv[1:] or SEEDS
    results = {arm: analyze(arm) for arm in arms}
    if len(results) == 2:
        a, b = results["ordinary"], results["guided"]
        results.update(nominal_se_guided_minus_ordinary=distance(b, a),
                       burn_speedup=a["burn_s"]/b["burn_s"], score_speedup=a["wall_s"]/b["wall_s"],
                       bulk_ess_per_second_ratio=b["bulk_ess_per_second"]/a["bulk_ess_per_second"])
    print(json.dumps(results, indent=2, allow_nan=False))
