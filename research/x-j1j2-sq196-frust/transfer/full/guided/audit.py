"""Check the two archived full pairs, including warm-up evidence.

From transfer/full, with the registered verifier checkout on PYTHONPATH,
run python guided/audit.py. No shared libraries or sampling are required.
"""
import json
import math
from pathlib import Path
import sys

from qrec_verify import research as R
from op_verify import combine

PIN = "ffc393fd7aad81eb2eac5acd3d85ed73bbc514d7"
SEEDS = {64: [181106452, 181106457], 96: [181109672, 181109683]}
PREVIOUS = {64: (-0.49652747, 0.0000368), 96: (-0.43998185, 0.0000162)}
if not __debug__:
    raise RuntimeError("Run without -O or PYTHONOPTIMIZE.")


def read(path):
    return json.loads(Path(path).read_text())


def check(n):
    d = Path("guided", str(n))
    p = read(d / "plan.json")
    assert p["mode"] == "research" and p["seeds"] == SEEDS[n]
    assert p["max_hours"] == 4 and p["spin_diagnostics"] is True
    inst = read(p["instance_file"])
    assert inst["instance_id"] == p["instance_id"] and inst["n_sites"] == n
    assert R.file_digest(p["reference_file"]) == p["reference_sha256"]
    assert read(d / "logpsi.log")["pass"] is True
    meta = p["provenance"]
    old = read(Path(str(n), "pair", "plan.json"))
    assert meta["verifier_commit"] == PIN and meta["verifier_sha256"] == R.source_digest()
    assert meta["checkpoint_sha256"] == R.file_digest(f"{n}/state.dat")
    assert meta["spin_guide_sha256"] == R.file_digest(p["spin_guide"])
    assert meta["spin_compact"] and meta["spin_burn"] is meta["spin_chains"] is None
    for key in ("instance_sha256", "checkpoint_sha256", "state_file_sha256"):
        assert meta[key] == old["provenance"][key]
    assert meta["state_file_sha256"] == read("parity.json")["library_sha256"]
    warm = read(f"{n}/warm.json")
    assert len(set(p["seeds"] + old["seeds"] + [warm["seed"]])) == 5
    cards, observations = [], []
    for j, label in enumerate(("first", "second")):
        card = read(d / f"{label}.json")
        diag = read(d / f"{label}.diagnostics.json")
        cards.append(card)
        assert card["research"] == meta == diag["provenance"]
        assert card["variant"] == label and card["seed"] == p["seeds"][j]
        assert card["state_hash"] == warm["state_hash"]
        assert card["n_burn"] == 4112 and card["stop"] == "budget" and diag["stop"] == "target"
        assert card["wall_s"] <= 4*3600 and not card["spin_screen"]
        assert card["n_samples"] == card["budget_samples"] == 65536
        assert card["n_chains"] == (256, 1024)[j] and not card.get("nonfinite_fields")
        assert card["full_budget"] and card["evidence"] == "research"
        assert diag["status"] == "finished" and not diag["early_abort"] and not diag["aborted"]
        assert diag["mode"] == "observe" and diag["blocks"][-1]["samples"] == 65536
        assert [r["sweeps"] for r in diag["burn"]] == [*range(4, 4096, 64), 4096, 4112]
        w = card["guided_burn"]
        assert w == diag["guided_burn"] and w["sweeps"] == w["reference_paths"] == 4096
        assert w["ordinary_extra"] == 16 and w["replicas"] == (16, 1)[j]
        paths = 4096 * w["replicas"] * card["n_chains"]
        assert w["inner_attempts"] == paths * n and w["direct_attempts"] == paths
        assert 0 <= w["replays"] <= paths and math.isfinite(w["max_drift"])
        assert 0 < w["min_physical_changes"] * card["n_chains"] <= w["physical_changed"]
        assert card["host_calls"]["configurations"] >= 2*paths + 16*n*(paths//4096)
        assert card["repeat_check"]["pass"] and card["repeat_check"]["n"]
        assert card["kernel_checks"] and all(c["pass"] and c["n"] for c in card["kernel_checks"])
        observations.append(dict(sampler=label, burn_s=diag["burn"][-1]["elapsed_s"],
                                 total_s=card["wall_s"], physical_change=w["physical_changed"] /
                                 (4096 * card["n_chains"]), replays=w["replays"],
                                 max_checked_error=w["max_final_error"], advisories=card["spin_advisories"]))
    assert not R.audit(inst, *cards)
    entry = read(d / "entry.json")
    assert entry == combine(inst, *cards)
    assert entry["verified"] and entry["claim_ready"] and entry["second_sampler"]
    summary = read(d / "summary.json")
    assert summary["mode"] == "research" and summary["passed"] and not summary["problems"]
    assert summary["warnings"] == [[g["name"] for g in c["gates"] + c.get("physics_gates", [])
                                    if g["status"] == "warn"] for c in cards]
    for k in ("agreement_sigmas", "energy_per_site", "sigma_per_site"):
        assert summary[k] == entry[k]
    e, s = summary["energy_per_site"], summary["sigma_per_site"]
    def z(x, y):
        return (e - x) / math.hypot(s, y)
    def distance(ref):
        return z(ref["energy_per_site"], ref["sigma_per_site"])
    return dict(sites=n, observations=observations, energy=e, sigma=s,
                agreement=entry["agreement_sigmas"], warnings=summary["warnings"],
                vs_submitted=distance(read(f"{n}/pair/summary.json")), vs_ordinary_screen=distance(warm),
                vs_previous=z(*PREVIOUS[n]), proposal_reduction=4096*n/(2*4096+16*n))


if __name__ == "__main__":
    print(json.dumps([check(n) for n in list(map(int, sys.argv[1:])) or SEEDS],
                     allow_nan=False, indent=2))
