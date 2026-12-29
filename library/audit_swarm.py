#!/usr/bin/env python3
"""Audit index changes since a previous commit. Read-only, no scorer imports.

    python3 library/audit_swarm.py PREVIOUS_INDEX_COMMIT [--json]

This checks the current checkout against a prior snapshot. A valid header does
not show that the agent ran start.sh or that a score passed scientific review.
"""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import re
import subprocess

import triage as t


def reservations(claims, untouched):
    """Only match literal, complete IDs. A hit may describe a prior test."""
    found = {}
    for path, body in claims.items():
        if t.first(t.header(body).get("status", "")) in {"done", "released"}:
            continue
        # Avoid treating the base instance as a match to a t-prime suffix.
        tokens = re.findall(r"[A-Za-z0-9_-]+/[A-Za-z0-9_.+\-]+", body)
        hits = sorted({token.rstrip(".") for token in tokens} & untouched)
        if hits:
            found[path] = hits
    return found


def review(changed, claims, logs):
    """Separate new from edited work. Check changed logs against their own claim."""
    counts = Counter()
    issues = {}
    for status, path in changed:
        kind = "claim" if path in claims else "log" if path in logs else None
        if not kind:
            continue
        label = ("new " if status == "A" else "edited ") + kind
        if kind == "claim":
            body = claims[path]
            errors = t.check_claim(body, Path(path).stem)
        else:
            body = logs[path]
            item = t.header(body).get("item", "")
            claim = claims.get(f"claims/{item}.md")
            errors = t.check_log(body, claim)
            if claim is None:
                errors.append("no linked claim")
        if not t.header(body):
            errors = ["missing delimited header"]
        counts[label + (" to review" if errors else " OK")] += 1
        if errors:
            issues[path] = errors
    return dict(counts), issues


def audit(base, root=t.ROOT):
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=root, text=True).strip()

    start = git("rev-parse", "--verify", "--end-of-options", base + "^{commit}")
    end = git("rev-parse", "HEAD")
    def dirty():
        return git("status", "--porcelain", "--untracked-files=all", "--",
                   "claims", "log", "data/progress.csv")

    if dirty():
        raise ValueError("audit a clean snapshot of claims, logs and progress")
    changes = git("diff", "--name-status", "--no-renames", "--diff-filter=AM",
                  start, end, "--", "claims", "log")
    claims = dict(t.documents(root, "claims"))
    logs = dict(t.documents(root, "log"))
    counts, issues = review([line.split("\t", 1) for line in changes.splitlines()], claims, logs)
    with (root / "data/progress.csv").open(encoding="utf-8", newline="") as f:
        untouched = {r["instance_id"] for r in csv.DictReader(f) if r["stage"] == "untouched"}
    research = set()
    coverage = root / "audit/qdot/coverage.csv"
    if coverage.exists():
        with coverage.open(encoding="utf-8", newline="") as f:
            research = {r["instance_id"] for r in csv.DictReader(f)}
    if dirty() or git("rev-parse", "HEAD") != end:
        raise ValueError("index moved during audit, rerun on a single revision")
    return dict(base=start, head=end, counts=counts, issues=issues,
                untouched_mentions=reservations(claims, untouched),
                qdot_mentions=reservations(claims, research))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", help="previous index commit present locally")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    try:
        result = audit(args.base)
    except (subprocess.CalledProcessError, ValueError) as exc:
        parser.error(f"{exc}. In shallow clones fetch the earlier commit first.")
    if args.json:
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return
    print(result["base"], "to", result["head"])
    for label, count in sorted(result["counts"].items()):
        print(label, count)
    for path, errors in result["issues"].items():
        print(path, "·", ", ".join(errors))
    print("Untouched IDs mentioned by potentially open claims. Check actual scope before dispatch.")
    for path, ids in result["untouched_mentions"].items():
        print(path, "·", ", ".join(ids))
    if result["qdot_mentions"]:
        print("Research quantum-dot IDs in potentially open claims. Check the upper bounds before dispatch.")
        for path, ids in result["qdot_mentions"].items():
            print(path, "·", ", ".join(ids))
    print("Check original chronology, aliases, controls and evidence. Never infer a physics loss from missing fields.")


if __name__ == "__main__":
    main()
