"""Audit the index against the scorecards it quotes. Standard library only.

This matches reported numbers to archived measurements, not PR heads to
binaries. A match is a reason to check the evidence before promotion.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def archived(folder):
    """Read the two actual cards named by a combination. Ignore stray reruns."""
    result = json.loads((folder / "entry.json").read_text())
    measurements = result["measurements"]
    if len(measurements) != 2 or len({m["seed"] for m in measurements}) != 2:
        raise ValueError(f"Expected two distinct seeds at {folder}")
    cards = []
    for m in measurements:
        if type(m["seed"]) is not int:
            raise ValueError(f"Invalid seed at {folder}")
        path = folder / f"score_{m['seed']}.json"
        c = json.loads(path.read_text())
        if (c["instance_id"] != result["instance_id"] or
            any(c[k] != m[k] for k in ("seed", "energy_per_site", "sigma_per_site",
                                        "state_hash", "n_samples", "variant", "qualified"))):
            raise ValueError(f"Scorecard disagrees with combination at {path}")
        cards.append(c)
    if [c["variant"] for c in cards] != result["variants"]:
        raise ValueError(f"Sampler labels disagree at {folder}")
    accelerated = any("C++ kernel" in c.get("evaluator", "") for c in cards)
    if not accelerated:
        return None
    pr = re.fullmatch(r"code/(\d+)/ck[.]npz", cards[0]["state"])
    if not pr or cards[0]["state"] != cards[1]["state"] or cards[0]["state_hash"] != cards[1]["state_hash"]:
        raise ValueError(f"Check PR and state identity at {folder}")
    return dict(pr=pr[1], instance=result["instance_id"], folder=folder.name,
                energy=result["energy_per_site"], sigma=result["sigma_per_site"],
                seed_1=cards[0]["seed"], seed_2=cards[1]["seed"], variant_1=cards[0]["variant"],
                variant_2=cards[1]["variant"], n_1=cards[0]["n_samples"], n_2=cards[1]["n_samples"],
                cpp_1="C++ kernel" in cards[0].get("evaluator", ""),
                cpp_2="C++ kernel" in cards[1].get("evaluator", ""),
                state_hash=cards[0]["state_hash"], verified=result["verified"],
                claim_ready=result["claim_ready"], problems=" | ".join(result["problems"]))


def match(e, s, ref):
    # The Q-04 table printed to 0.01 microhartree, except larger errors
    # printed to 0.1 microhartree. Do not use statistical uncertainty here.
    if not e or not s:
        return False
    return (abs(float(e)-ref["energy"]) <= 5.001e-9 and
            abs(float(s)-ref["sigma"]) <= (5.001e-8 if ref["sigma"] >= 1e-5 else 5.001e-9))


def matching_cards(row, refs, col_e, col_s):
    """Check copied estimates across PR numbers. Never pair fields from different estimates."""
    e, s = row[col_e], row[col_s]
    if not e and not s:
        e, s = row["energy"], row["sigma"]
    return [r for r in refs if r["instance"] == row["instance_id"] and match(e, s, r)]


def scan(root=ROOT):
    refs = {}
    for entry in sorted((root / "data").glob("Q-04*/entry.json")):
        r = archived(entry.parent)
        if not r:
            continue
        key = (r["pr"], r["instance"])
        if key in refs:
            raise ValueError(f"Multiple Q-04 combinations for {key}")
        refs[key] = r
    lattice = {(r["pr"], r["instance"]): r for r in read(root / "audit/checkpoints.csv")
               if r["category"] in {"spin-short-burn", "hubbard-possible-short-burn"}}
    errors = []
    for ref in refs.values():
        ref.update(matches_full_columns=False, matches_map_input=False)
    # A legacy "full x2" covers many incompatible protocols. Match exact
    # quoted values only. Later independent checks should be recorded separately.
    receipt = root / "audit/budget/entries.csv"
    reviewed = {(r["pr"], r["instance_id"]): r for r in read(receipt)} if receipt.exists() else {}
    for table, col_e, col_s, label in (
        ("entries.csv", "full_energy", "full_sigma", "matches_full_columns"),
        ("our-results.csv", "energy", "sigma", "matches_map_input"),
    ):
        for row in read(root / "data" / table):
            if row.get("team", "jjoshua2") != "jjoshua2":
                continue
            k = row["pr"], row["instance_id"]
            unmodified = row.get("checks") in ("full x1", "full x2", "upstream pair") or row.get("evidence") == "passed"
            prior = reviewed.get(k)
            quote = (row[col_e], row[col_s])
            if not any(quote):
                quote = (row["energy"], row["sigma"])
            if (prior and prior["checks"] != "upstream pair" and unmodified and all(quote)
                    and tuple(map(float, quote)) == (float(prior["energy"]), float(prior["sigma"]))):
                errors.append(f"{table} #{k[0]} {k[1]} repeats the {prior['checks']} estimate "
                              "as unmodified. Check audit/budget/entries.csv and any fresh cards.")
            for ref in matching_cards(row, refs.values(), col_e, col_s):
                if ref["pr"] == k[0] and row[col_e] and row[col_s]:
                    ref[label] = True
                if unmodified:
                    errors.append(f"{table} #{k[0]} matches accelerated {ref['folder']} "
                                  f"on #{ref['pr']}. Check evidence before crediting a verifier pass.")
            if k in lattice and row["energy"] and float(row["energy"]) == float(lattice[k]["submitted"]) and unmodified:
                errors.append(f"{table} #{k[0]} quotes a flagged lattice measurement as a verifier pass")
    return sorted(refs.values(), key=lambda r: int(r["pr"])), errors


def unlinked_pairs(root=ROOT):
    """Surface a possible stale row. Names and matching values cannot certify a pair."""
    entries = {(r["pr"], r["instance_id"]): r for r in read(root / "data/entries.csv")
               if r.get("team") == "jjoshua2"}
    for path in sorted((root / "audit/runs").glob("*/summary.json")):
        folder = path.parent
        number = folder.name.split("-", 1)[0]
        plan = folder / "plan.json"
        if not number.isdigit() or not plan.is_file():
            continue
        result = json.loads(path.read_text())
        if result.get("passed") is not True:
            continue
        instance = json.loads(plan.read_text()).get("instance_id")
        row = entries.get((number, instance))
        if row and row.get("checks") in ("own sampling", "short run", "full x1", ""):
            yield (f"Review #{number} {instance}: {folder.name} reports a passing pair but "
                   f"the table says {row['checks'] or 'unknown'}. Match inputs and both cards first.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--csv", type=Path, help="Write card matches to a new file")
    a = p.parse_args()
    rows, errors = scan()
    if a.csv:
        with a.csv.open("x", newline="") as f:
            w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    for notice in unlinked_pairs():
        print(notice, file=sys.stderr)
    for error in errors:
        print(error, file=sys.stderr)
    print(f"Checked {len(rows)} accelerated combinations and any reviewed entry matches. "
          f"Found {len(errors)} conflicting labels.")
    return int(bool(errors))


if __name__ == "__main__":
    sys.exit(main())
