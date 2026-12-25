#!/usr/bin/env python3
"""Read the active finite proof index; count labels rather than algorithms.
No numerical ordering or changes to source data. Use a pinned CSV for comparisons.
"""
import argparse
import csv
import json
from collections import Counter

def census(path):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    ids = [r["instance"] for r in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("Active index includes repeated instance IDs")
    keys = Counter(r["proof_key"] for r in rows)
    families = Counter(r["instance"].split("/", 1)[0] for r in rows)
    rank = sorted(keys.items(), key=lambda z: (-z[1], z[0]))
    hist = sum(int(r["historical_row_count"]) for r in rows)
    return {
        "distinct_active_instances": len(ids),
        "historical_rows": hist,
        "distinct_active_proof_key_labels": len(keys),
        "one_instance_labels": sum(v == 1 for v in keys.values()),
        "top10_active_coverage": sum(v for _, v in rank[:10]),
        "proof_keys": rank,
        "families": sorted(families.items(), key=lambda z: (-z[1], z[0])),
        "scope": "Counts of proof-key labels, not algorithms, successful attempts, priority, or official acceptance."
    }

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv", nargs="?", default="BEST_CERTIFIED_LOWER_BOUNDS.csv")
    a = p.parse_args()
    print(json.dumps(census(a.csv), indent=2, ensure_ascii=False))
