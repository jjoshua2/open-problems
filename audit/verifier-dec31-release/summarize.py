"""Create a per-attempt ledger from complete public replays and known failures.

Run in this directory with Python 3. Private progress files are never inputs.
A difference is relative to the frozen comparison, not the current record.
"""
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

import read_receipts as reader

HERE = reader.HERE
ROWS = {int(r["pr"]): r for r in reader.table("pairs.csv")}
RECOVERY_RUN = "53061658974"


def details(pr, path):
    row = ROWS[pr]
    rel = path.relative_to(HERE)
    run = rel.parts[1] if rel.parts[0] == "jobs" else "local"
    group = {p.stem: json.loads(p.read_text()) for p in path.glob("*.json")}
    meta = group["plan"]["provenance"]
    recovered = (pr == 523 and meta["verifier_commit"] == reader.RECOVERY_523[0])
    if run != (RECOVERY_RUN if recovered else row["run"]):
        raise ValueError(f"wrong workflow for {rel}")
    if row["checkpoint_sha256"] != meta["checkpoint_sha256"] or [
            int(row[k]) for k in ("seed1", "seed2")] != group["plan"]["seeds"]:
        raise ValueError(f"wrong inputs for {rel}")
    status, detail = reader.validate(pr, group)
    if status == "partial":
        raise ValueError(f"missing evidence for {rel}: {detail}")
    ok = status in ("verified", "accelerated")
    cards = [group[tag] for tag in ("first", "second") if tag in group]
    summary = group["summary"]
    energy = summary["energy_per_site"] if ok else ""
    sigma = summary["sigma_per_site"] if ok else ""
    delta = energy - float(row["energy"]) if ok else ""
    warnings = [",".join(g["name"] for g in c["gates"] + c.get("physics_gates", [])
                         if g.get("status") == "warn") or "-" for c in cards]
    qr = [abs(c["log_norm"] - c["sampling"]["qr_log_norm_squared"])
          for c in cards if c.get("kind") == "mps" and "sampling" in c]
    z = [abs(c["sampling"]["z"]) for c in cards if c.get("kind") == "mps" and "sampling" in c]
    return dict(pr=pr, instance=row["instance"], receipts=rel.as_posix(), status=status,
                comparison=row["comparison"], prior_energy=row["energy"], prior_sigma=row["sigma"],
                energy=energy, sigma=sigma, delta_per_site=delta,
                warnings=" / ".join(warnings),
                unreliable_seeds=" ".join(map(str, summary.get("unreliable_sigma_seeds", []))),
                samples=" / ".join(str(c.get("n_samples") or 0) for c in cards),
                burn=" / ".join(str(c.get("n_burn", "-")) for c in cards),
                chains=" / ".join(str(c.get("n_chains", "-")) for c in cards),
                max_abs_qr_difference=max(qr, default=""), max_abs_sampling_z=max(z, default=""),
                variance_skipped=" / ".join(str(c.get("variance_skipped") or "-") for c in cards),
                scoring_seconds=round(sum(c.get("wall_s", 0) for c in cards), 3),
                issue="" if ok else detail)


def main():
    runs = [(229, HERE / "mps-229/retry")]
    runs.extend((int(p.name), p) for p in sorted((HERE / "jobs").glob("*/*/*")) if p.is_dir())
    records = [details(pr, p) for pr, p in sorted(runs)]
    with (HERE / "results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    files = sorted([*(HERE / "jobs").rglob("*.json"), *(HERE / "mps-229").rglob("*.json")])
    with (HERE / "cards.sha256").open("w") as stream:
        for p in files:
            print(hashlib.sha256(p.read_bytes()).hexdigest(), " " + p.relative_to(HERE).as_posix(), file=stream)
    mps = [x for x in records if x["comparison"] == "indexed exact" and x["status"] == "verified"]
    print("Outcomes per attempt", dict(Counter(x["status"] for x in records)))
    print("Pairs with no stored attempt", len(ROWS.keys() - {r["pr"] for r in records}))
    print("MPO pairs", len(mps), "with any optional variance omitted",
          sum(r["variance_skipped"] != "- / -" for r in mps))
    for key in ("delta_per_site", "max_abs_qr_difference", "max_abs_sampling_z"):
        r = max(mps, key=lambda x: abs(x[key]))
        print(key, r["pr"], r[key])


if __name__ == "__main__":
    main()
