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
    if status in ("verified", "accelerated"):
        replay = op.combine(inst, cards["first"], cards["second"])
        reader.check(replay == cards["entry"], f"entry differs for {pr}: {replay.get('problems')}")
        print(pr, status, "complete entry reproduced")
    else:
        print(pr, status, "no passing pair", cards.get("summary", {}).get("problems"))
