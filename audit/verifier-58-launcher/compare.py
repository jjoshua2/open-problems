"""Cross-check the new and old synthetic measurements and the negative controls.

Usage: python compare.py BEFORE_DIR AFTER_DIR BEFORE_PROBE.json AFTER_PROBE.json
"""
import hashlib
import json
from pathlib import Path
import sys

before, after, old_probe, new_probe = map(Path, sys.argv[1:])


def normalize(x):
    if isinstance(x, dict):
        return {k: normalize(v) for k, v in x.items() if k not in ("wall_s", "share_of_run",
                                                                  "verifier_sha256", "verifier_commit")}
    if isinstance(x, list):
        return [normalize(v) for v in x]
    return x


def negative_cases(path):
    d = json.loads(path.read_text())
    return {(run, name): r["accepted"] for run, data in d["trials"].items() for name, r in data.items()}


old, new = negative_cases(old_probe), negative_cases(new_probe)
assert old.keys() == new.keys() and len(old) == 36 and all(old.values()) and not any(new.values())
evidence = {}
for run in ("whole", "cut"):
    for name in ("first", "second", "summary", "entry", "plan"):
        path = Path(run, name + ".json")
        a, b = [json.loads((d / path).read_text()) for d in (before, after)]
        if name in ("first", "second"):
            assert "thin" not in a and "repeat_check" not in a
            assert b.pop("thin") == 8
            rep = b.pop("repeat_check")
            assert rep["pass"] and rep["n"] == 864 and rep["max_diff"] <= rep["tol"] == 1e-8
        assert normalize(a) == normalize(b), path
        evidence[str(path)] = hashlib.sha256(json.dumps(normalize(a), sort_keys=True).encode()).hexdigest()
print(json.dumps(dict(accepted_before=sum(old.values()), accepted_after=sum(new.values()),
                      matched_sha256=evidence), indent=2))
