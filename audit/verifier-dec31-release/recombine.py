"""Recheck saved JSON using the exact scorer source and original instance.

Use a trusted clean checkout of the original scorer for each run. The
instance repository is quantum-many-body-leaderboard/quantum-many-body-leaderboard
at 8f93cdc52874c5da118c520485f6ce9b5d2eda16. No resampling or network access.
"""
import argparse
import json
import sys
from pathlib import Path

import read_receipts as reader

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("runtime", type=Path, help="matching verifier checkout")
p.add_argument("data", type=Path, help="directory containing MODEL/INSTANCE.json")
p.add_argument("run", help="workflow ID, or local for #229")
args = p.parse_args()
sys.path.insert(0, str(args.runtime.resolve()))
import op_verify as op
import run_pair

root = reader.HERE
paths = ([root / "mps-229/retry"] if args.run == "local"
         else sorted((root / "jobs" / str(int(args.run))).glob("*/*")))
reader.check(paths, "no stored receipts")
digest = op.R.source_digest()
for path in paths:
    pr = 229 if args.run == "local" else int(path.name)
    cards = {f.stem: json.loads(f.read_text()) for f in path.glob("*.json")}
    status, _ = reader.validate(pr, cards)
    plan = cards["plan"]
    reader.check(plan["provenance"]["verifier_sha256"] == digest, "wrong scorer")
    name = reader.ARCHIVE[pr]["instance"]
    inst = json.loads((args.data / (name + ".json")).read_text())
    reader.check(op.R.fingerprint(inst) == reader.PINS[pr]["instance_sha256"], "wrong instance")
    if status == "partial":
        print(pr, "interrupted", reader.timeout_receipt(pr, path, cards))
        continue
    summary = cards["summary"]
    for label, seed in zip(("first", "second"), plan["seeds"]):
        if label not in cards:
            continue
        c = cards[label]
        issues = run_pair.check_score(inst, c, seed, label, plan["inputs"][0] == "--mps",
                                      plan["provenance"], False)
        if summary.get("score") == label + ".json":
            reader.check(summary["failed_stage"] == label and summary["failed_checks"] == run_pair.failed_checks(c)
                         and summary["n_samples"] == c.get("n_samples") and summary["stop"] == c.get("stop"),
                         f"failed measurement differs for {pr}")
            reader.check(issues == summary["problems"] if issues else summary["returncode"] != 0,
                         f"reason for failed score differs for {pr}")
        else:
            reader.check(not issues, f"score differs for {pr} {label}: {issues}")
    if "entry" in cards:
        replay = op.combine(inst, cards["first"], cards["second"])
        reader.check(replay == cards["entry"], f"entry differs for {pr}: {replay.get('problems')}")
    if status in ("verified", "accelerated"):
        print(pr, status, "complete entry reproduced")
    else:
        print(pr, status, "no passing pair", cards.get("summary", {}).get("problems"))
