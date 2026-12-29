"""Regenerate the research-only QDot2D inventory from the frozen leaderboard data."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys


def rows(data, verifier):
    sys.path.insert(0, str(verifier))
    from qrec_verify import external as EX, instance as I, quantum_dot as Q, research as R

    index = Path(__file__).resolve().parents[2]
    with (index/"data/progress.csv").open() as stream:
        indexed = {r["instance_id"]: r for r in csv.DictReader(stream) if r["family"] == "QDot2D"}
    uppers = (index/"CERTIFIED_FINITE_VARIATIONAL_UPPERS.md").read_text()
    upper_ids = {s.split("|")[1].strip() for s in uppers.splitlines() if s.startswith("| QDot2D/")}
    for name in sorted(indexed, key=lambda s: (int(s.split("_")[1]), s)):
        inst = json.loads((data/(name+".json")).read_text())
        info = Q.info(inst)
        dot = Q.dot_of(inst)
        ref = info["known_state"]["energy_total"]
        threshold = info["plausibility_threshold"]["energy"]
        if (inst["instance_id"] != name or I.per_site_divisor(inst) != 1 or EX.n_dof(inst) != 2*dot.n
                or not EX.continuous(inst) or not (0 < threshold <= ref < math.inf)
                or info["budget_samples"] != R.budget(inst)):
            raise ValueError(name)
        target = info.get("target")
        yield dict(instance_id=name, electrons=dot.n, omega=dot.omega,
                   listed_total=target["energy_per_site"] if target else "",
                   upper_table_mention=name in upper_ids,
                   determinant_total=round(ref, 11), samples_per_score=R.budget(inst),
                   thin=max(Q.QDOT["thin"], 8*dot.n), burn_all=R.burn_floor(inst, "first"),
                   burn_one=R.burn_floor(inst, "second"), instance_sha256=R.fingerprint(inst))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path, help="leaderboard data directory")
    p.add_argument("verifier", type=Path, help="research-stable checkout or bundled verifier")
    args = p.parse_args()
    table = list(rows(args.data.resolve(), args.verifier.resolve()))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(table[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(table)
