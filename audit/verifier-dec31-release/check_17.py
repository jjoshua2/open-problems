"""Validate #17's handoff from the first job, optionally against the final job."""
import argparse
import collections
import hashlib
import json
import sys
from pathlib import Path

import read_receipts as reader


def check_handoff(log, pair, instance, runner):
    chunks = collections.defaultdict(dict)
    for line in log.read_text(errors="replace").splitlines():
        match = reader.CARD.search(line)
        if not match:
            continue
        pr, name, pos, data = match.groups()
        reader.check(pr == "17" and name in ("plan", "first"), "wrong handoff")
        reader.check(chunks[name].setdefault(int(pos), data) == data, "conflicting chunks")
    reader.check(set(chunks) == {"plan", "first"}, "missing file")
    records = {k: reader.decode(v) for k, v in chunks.items()}
    group = {k: v[1] for k, v in records.items()}
    plan = group["plan"]
    reader.check(reader.validate(17, group) == ("partial", "missing summary"), "unexpected verdict")
    reader.check(plan["provenance"]["verifier_commit"] == reader.RECOVERY_17, "wrong attempt")
    reader.check(runner.R.source_digest() == reader.FINAL and
                 runner.R.fingerprint(instance) == reader.PINS[17]["instance_sha256"], "wrong scorer or instance")
    issues = runner.check_score(instance, group["first"], 20310017, "first", False, plan["provenance"], False)
    reader.check(not issues, f"first score rejected: {issues}")
    for name, (raw, _) in records.items():
        if pair:
            reader.check((pair / (name + ".json")).read_bytes() == raw, "changed " + name)
        print(name, hashlib.sha256(raw).hexdigest())
    print("First card only. Pair verdict requires the second job and recombine.py.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runtime", type=Path)
    parser.add_argument("data", type=Path)
    parser.add_argument("first_log", type=Path)
    parser.add_argument("--pair", type=Path, help="decoded receipt directory from the matching second job")
    args = parser.parse_args()
    sys.path.insert(0, str(args.runtime.resolve()))
    import run_pair
    inst = json.loads((args.data / (reader.ARCHIVE[17]["instance"] + ".json")).read_text())
    check_handoff(args.first_log, args.pair, inst, run_pair)
