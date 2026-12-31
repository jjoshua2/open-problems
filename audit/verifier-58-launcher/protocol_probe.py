"""Audit copies of both full-budget HEG cards without changing the originals.

Usage from the workspace root: python protocol_probe.py STAGED_INDEX OUTPUT_OF_BUNDLE_CONTROL
"""
import copy
import json
from pathlib import Path
import sys

index, work = map(Path, sys.argv[1:])
sys.path.insert(0, str(index.resolve() / "verifier"))
from op_verify import combine
from qrec_verify import research as R


def inspect(case):
    inst = json.loads((work / "instance.json").read_text())
    a, b = [json.loads((work / case / name).read_text()) for name in ("first.json", "second.json")]
    clean = combine(inst, a, b)
    assert clean["verified"] and not clean["problems"], clean
    assert R.revision() == a["research"]["verifier_commit"] == b["research"]["verifier_commit"]
    edits = dict(short_spacing={"thin": 1}, wrong_description={"sampler": "other"},
                 wrong_floor={"minimum_burn": 1}, invented_cap={"burn_cap_reached": True},
                 impossible_step={"step_bohr": 1e18}, spurious_target={"stop": "target"},
                 impossible_stop={"resumed_at": [{"burn": 1, "blocks": 0}]},
                 unplanned_refresh={"burnin_refresh": {"attempted": 1, "accepted": 2}},
                 truncated_repeat={"repeat_check": {"pass": True}})
    outcome = {}
    for label, original, other in (("first", a, b), ("second", b, a)):
        for name, edit in edits.items():
            card = copy.deepcopy(original)
            card.update(edit)
            result = combine(inst, card, other)
            outcome[label + "/" + name] = dict(accepted=any(result.get(k) for k in
                ("verified", "claim_ready", "accelerated_pair", "new_record", "first_state_candidate")),
                problems=result["problems"])
    return outcome


print(json.dumps({"revision": R.revision(), "trials": {name: inspect(name) for name in ("whole", "cut")}}, indent=2))
